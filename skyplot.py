# -*- coding: utf-8 -*-
"""
Created on Tue Nov 11 11:05:08 2025

The (hopefully) final version of skyplot, for all your skyplotting needs.

CHANGES in this version:
- The night is divided into windows of 1 second.
- Every target gets its own observing time (t_exp, in whole seconds) when it is added.
- A first visit to a target occupies t_slew + t_exp windows.
- A visit directly after a visit to the same target (repeat) skips the slew and only
  reserves t_readout + t_exp windows.
- make_schedule has two ways of ordering (strategy) and two ways of balancing (mode):
    strategy: "alternating" (alias "alternate") or "consecutive"   (as before)
    mode:     "equal_visits" -> every target gets the same number of visits
              "equal_time"   -> every target gets the same total observing time
- create_script merges back-to-back visits of the same target under one header.

IMPORTANT: UTC is used everywhere, but the mount might be set to CET (UTC+1)!

@author: Alexander
"""

# imports
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.dates as mdates # required for datetime plotting
from astropy.coordinates import EarthLocation, SkyCoord, AltAz
from astropy.time import Time
import astropy.units as u
from astroplan import Observer # used to find sunset/sunrise
from datetime import datetime # validate date format
from pathlib import Path # checking save path validity

#%% Helper function needed later

def mins_to_h(h, m, s):
    sign = -1 if h < 0 else 1
    return sign * (abs(h) + m / 60 + s / 3600)

#%% Class definition

class SkyPlot:
    def __init__(self, date, lon=None, lat=None, h=None, t_slew=10, t_readout=1):
        """
        date      : "YYYY-MM-DD"
        t_slew    : time in s reserved in front of the first visit to a target (slewing).
        t_readout : time in s reserved in front of every repeat visit to the same target
                    (readout between exposures, no slewing needed).
        A first visit takes t_slew + t_exp windows of 1 s, a repeat visit t_readout + t_exp.
        """

        # variable definitions
        self.min_zenith_angle = 30 # default, can change later
        self.star_lib = {}   # altitude (deg) per second
        self.star_azi = {}   # azimuth (rad) per second
        self.star_ra = {}
        self.star_dec = {}
        self.star_texp = {}  # observing time per visit (s), set when adding the star
        self.schedule = []   # list of (start_slot, star, lead), filled by make_schedule
                             # lead = slew/readout time reserved before the exposure

        # slewing and readout time
        for label, val in (("t_slew", t_slew), ("t_readout", t_readout)):
            if val < 0 or int(val) != val:
                raise ValueError(f"{label} must be a non-negative whole number of seconds")
        self.t_slew = int(t_slew)
        self.t_readout = int(t_readout)

        # empty save locations
        self.save_path = None

        # validate date format
        try:
            self.date = datetime.strptime(date, "%Y-%m-%d").date()
        except ValueError:
            raise ValueError(
                f"Invalid date format: '{date}'. Expected format is 'YYYY-MM-DD' (e.g., 2025-11-03)."
            )

        # handle default coordinates
        self.lon = mins_to_h(4, 57, 17.84) if lon is None else lon
        self.lat = mins_to_h(52, 21, 15.66) if lat is None else lat
        self.h = 5 if h is None else h # m

        # define observer
        location = EarthLocation(lat=self.lat*u.deg, lon=self.lon*u.deg, height=self.h*u.m)
        self.obs = Observer(location=location, timezone="UTC")

        # find dark hours
        self.datet = Time(f"{date} 20:00:00")
        self.naut_start = self.obs.twilight_evening_nautical(self.datet, which='nearest').to_datetime()
        self.naut_end = self.obs.twilight_morning_nautical(self.datet, which='next').to_datetime()
        dark_duration = self.naut_end - self.naut_start
        hours_dark = dark_duration.total_seconds() / 3600

        # print successful initialize
        print(f"Created observer at {self.lat:.3f} lat, {self.lon:.3f} long on {date}.")
        print(f"Total hours of nautical darkness: {hours_dark:.2f}")

        # create 1 second windows
        self.N_slots = int(dark_duration.total_seconds())
        self.observation_time = Time(self.naut_start) + np.arange(self.N_slots) * u.s
        print(f"Total amount of 1 s windows: {self.N_slots}")

        # creating an altaz frame for later
        self.altaz_frame = AltAz(obstime=self.observation_time, location=location)

    # Adding targets

    @staticmethod
    def _check_t_exp(star_name, t_exp):
        if t_exp is None:
            raise ValueError(f"'{star_name}': give an observing time t_exp (whole seconds).")
        if t_exp <= 0 or int(t_exp) != t_exp:
            raise ValueError(f"'{star_name}': t_exp must be a positive whole number of seconds, got {t_exp}.")
        return int(t_exp)

    def _store_star(self, star_name, star_coord, t_exp):
        t_exp = self._check_t_exp(star_name, t_exp)

        # transform to altaz frame
        star_altaz = star_coord.transform_to(self.altaz_frame)

        # saving in dictionaries
        self.star_lib[star_name] = star_altaz.alt.degree
        self.star_azi[star_name] = star_altaz.az.radian
        self.star_ra[star_name] = star_coord.ra
        self.star_dec[star_name] = star_coord.dec
        self.star_texp[star_name] = t_exp

    def add_star_name(self, star_name, t_exp):
        """Add a target by name (Simbad). t_exp = observing time per visit in s."""
        star_coord = SkyCoord.from_name(star_name)
        self._store_star(star_name, star_coord, t_exp)

    def add_star_coords(self, star_name, ra, dec, t_exp):
        """Add a target by coordinates. t_exp = observing time per visit in s."""
        star_coord = SkyCoord(ra=ra, dec=dec, frame="icrs")
        self._store_star(star_name, star_coord, t_exp)

    def min_airmass(self, max_airmass=2):
        self.min_zenith_angle = np.arcsin(1/max_airmass) * 180 / np.pi # convert to deg
        print(f"Min altitude angle set of {self.min_zenith_angle:.2f} degrees.")

    # Scheduling

    def make_schedule(self, cooldown=1, strategy="alternating", mode="equal_visits",
                      visits_per_star=None, group_size=1):
        """
        strategy : "alternating" (alias "alternate")
                   Switches between stars over the night, using cooldown and group_size.
                   "consecutive"
                   Observes each star in one block, in the order the stars were added.
        mode     : "equal_visits" (default)
                   Every star gets the same number of visits, irrespective of t_exp.
                   "equal_time"
                   Every star gets the same total observing time
                   (10 visits of 1 s equals 1 visit of 10 s).
        cooldown : only used by "alternating". Number of turns (groups) that must happen
                   between two turns of the same star (relaxed if nothing else is visible).
        group_size : only used by "alternating". Number of exposures taken back-to-back
                   each time a star is picked. 1 = plain alternating.
        visits_per_star : only used by "consecutive". Optional int or {star: int} that
                   overrides the number of visits computed from `mode`.
        """
        self.star_names = list(self.star_lib.keys())
        if not self.star_names:
            raise ValueError("No stars added yet, use add_star_name/add_star_coords first")

        strategy = strategy.lower()
        mode = mode.lower()
        if mode not in ("equal_visits", "equal_time"):
            raise ValueError(f"Unknown mode '{mode}'. Use 'equal_visits' or 'equal_time'.")

        if int(group_size) != group_size or group_size < 1:
            raise ValueError("group_size must be a whole number >= 1")
        group_size = int(group_size)

        # length of a visit in windows:
        #   first visit (slewing + observing), repeat visit (readout + observing)
        self.first_len = {s: self.t_slew + self.star_texp[s] for s in self.star_names}
        self.repeat_len = {s: self.t_readout + self.star_texp[s] for s in self.star_names}

        # cumulative count of "below altitude limit" windows, used to check
        # in O(1) if a star is above the limit during a whole visit
        self._bad_cum = {
            s: np.concatenate(([0], np.cumsum(self.star_lib[s] <= self.min_zenith_angle)))
            for s in self.star_names
        }

        if strategy in ("alternating", "alternate"):
            visits = self._schedule_alternating(cooldown, mode, group_size)
        elif strategy == "consecutive":
            visits = self._schedule_consecutive(mode, visits_per_star)
        else:
            raise ValueError(
                f"Unknown strategy '{strategy}'. Use 'alternating' or 'consecutive'."
            )

        self.schedule = visits
        self._build_observation_lists(visits)
        self._print_summary()
        self._warn_unscheduled()

    def _fits(self, star, i, L):
        """True if a visit of L windows to `star` starting at window i fits in the night
        and the star is above the altitude limit during the whole visit."""
        if i + L > self.N_slots:
            return False
        bc = self._bad_cum[star]
        return bc[i + L] - bc[i] == 0

    def _schedule_alternating(self, cooldown, mode, group_size):
        visits = []
        n_visits = {s: 0 for s in self.star_names}
        exp_time = {s: 0 for s in self.star_names}

        # cooldown mechanic (counted in turns, one turn = one group), start at large negative
        last_used = {s: -999 for s in self.star_names}

        # what to balance
        key = (lambda s: n_visits[s]) if mode == "equal_visits" else (lambda s: exp_time[s])

        i = 0 # current window
        turn_no = 0
        last_star = None # star of the previous visit
        last_end = -1    # window at which the previous visit ended
        while i < self.N_slots:
            # lead time per star: readout if it directly continues the previous visit, else slew
            lead = {s: (self.t_readout if (s == last_star and i == last_end) else self.t_slew)
                    for s in self.star_names}
            visible = [s for s in self.star_names
                       if self._fits(s, i, lead[s] + self.star_texp[s])]

            # nothing can be observed starting from this window, try the next second
            if not visible:
                i += 1
                continue

            # filter out recently used stars
            eligible = [s for s in visible if turn_no - last_used[s] > cooldown]
            if not eligible:
                eligible = visible # if all in cooldown, relax the rule

            # pick star with least visits / least observing time (ties: order of adding)
            chosen = min(eligible, key=key)

            # take up to group_size exposures of the chosen star back-to-back
            for k in range(group_size):
                ld = lead[chosen] if k == 0 else self.t_readout
                L = ld + self.star_texp[chosen]

                # the first exposure is guaranteed to fit, later ones need a check
                # (star may set, or the night may end, before the group is complete)
                if k > 0 and not self._fits(chosen, i, L):
                    break

                visits.append((i, chosen, ld))
                n_visits[chosen] += 1
                exp_time[chosen] += self.star_texp[chosen]
                i += L

            last_used[chosen] = turn_no
            turn_no += 1
            last_star, last_end = chosen, i

        return visits

    def _run_len(self, star, n):
        """Windows needed for n back-to-back visits to a star (1 slew + n-1 readouts)."""
        if n <= 0:
            return 0
        return self.first_len[star] + (n - 1) * self.repeat_len[star]

    def _consecutive_visit_counts(self, mode, visits_per_star):
        names = self.star_names
        t = self.star_texp
        N = self.N_slots

        if mode == "equal_visits":
            # largest n such that n visits of every star fit in the night
            n = 0
            while sum(self._run_len(s, n + 1) for s in names) <= N:
                n += 1
            counts = {s: n for s in names}
            key = lambda s: counts[s]
        else:
            # common observing time T per star, such that the runs together fill the night
            spare = N - sum(self.first_len[s] - self.repeat_len[s] for s in names)
            T = max(spare / sum(self.repeat_len[s] / t[s] for s in names), 0)
            counts = {s: int(T // t[s]) for s in names}
            key = lambda s: counts[s] * t[s]

        # hand out leftover time as extra visits to the star that is furthest behind
        extra_cost = lambda s: self.first_len[s] if counts[s] == 0 else self.repeat_len[s]
        left = N - sum(self._run_len(s, counts[s]) for s in names)
        while True:
            candidates = [s for s in names if extra_cost(s) <= left]
            if not candidates:
                break
            s = min(candidates, key=key)
            left -= extra_cost(s)
            counts[s] += 1

        # manual override
        if visits_per_star is not None:
            if isinstance(visits_per_star, dict):
                unknown = set(visits_per_star) - set(names)
                if unknown:
                    raise ValueError(f"visits_per_star contains unknown star(s): {sorted(unknown)}. "
                                     f"Known stars: {names}")
            for s in names:
                n = visits_per_star.get(s) if isinstance(visits_per_star, dict) else visits_per_star
                if n is not None:
                    counts[s] = int(n)

        return counts

    def _schedule_consecutive(self, mode, visits_per_star):
        counts = self._consecutive_visit_counts(mode, visits_per_star)

        visits = []
        blanked = 0
        i = 0
        last_star = None
        last_end = -1
        for star in self.star_names:
            for k in range(counts[star]):
                # repeat visit if it directly continues a scheduled visit to the same star
                is_repeat = (star == last_star and i == last_end)
                lead = self.t_readout if is_repeat else self.t_slew
                L = lead + self.star_texp[star]

                if i + L > self.N_slots:
                    break # night is over

                # blank out visits where the star is below the altitude limit
                if self._fits(star, i, L):
                    visits.append((i, star, lead))
                    i += L
                    last_star, last_end = star, i
                else:
                    blanked += 1
                    i += self.first_len[star] if k == 0 else self.repeat_len[star]

        if blanked:
            print(f"NOTE: {blanked} planned visit(s) were dropped because the star was "
                  f"below the altitude limit.")
        return visits

    def _build_observation_lists(self, visits):
        # retrieve coordinate lists per star (one point per visit, at start of the exposure)
        self.obs_alt = {}    # altitude per visit
        self.obs_azi = {}    # azimuth per visit
        self.obs_times = {}  # time per visit
        self.obs_starts = {} # window index at which each visit starts (incl. slew/readout)
        for star in self.star_names:
            sel = [(st, ld) for st, s, ld in visits if s == star]
            starts = np.array([st for st, _ in sel], dtype=int)
            leads = np.array([ld for _, ld in sel], dtype=int)
            idx = starts + leads # start of the actual exposure
            self.obs_starts[star] = starts
            self.obs_alt[star] = self.star_lib[star][idx]
            self.obs_azi[star] = self.star_azi[star][idx]
            self.obs_times[star] = self.observation_time[idx]

    def _print_summary(self):
        busy = sum(ld + self.star_texp[s] for _, s, ld in self.schedule)
        print("Schedule summary:")
        for star in self.star_names:
            n = len(self.obs_starts[star])
            t = self.star_texp[star]
            print(f"  {star}: {n} visits x {t} s = {n * t} s observing time")
        print(f"  Night: {self.N_slots} s, used (incl. slewing/readout): {busy} s, idle: {self.N_slots - busy} s")

    def _warn_unscheduled(self):
        scheduled = {s for _, s, _ in self.schedule}
        for star in self.star_names:
            if star in scheduled:
                continue

            L = self.first_len[star]
            if L <= self.N_slots:
                bc = self._bad_cum[star]
                ok = np.where((bc[L:] - bc[:-L]) == 0)[0] # start windows where a full visit fits
            else:
                ok = np.array([], dtype=int)

            if len(ok) == 0:
                print(f"WARNING: '{star}' was not scheduled, it is never above the altitude limit "
                      f"({self.min_zenith_angle:.1f}°) for a full visit of {L} s during this night. "
                      f"Try observing it on a different date.")
            else:
                t_first = self.observation_time[ok[0]]
                t_last = self.observation_time[ok[-1] + L - 1]
                print(f"WARNING: '{star}' was not scheduled, but a full visit of {L} s fits between "
                      f"{t_first.strftime('%H:%M')} and {t_last.strftime('%H:%M')} UTC. "
                      f"Other stars took that time, so schedule '{star}' at a different time.")

    # Plotting

    def polar_plot(self, big_labels=False):
        fig = plt.figure(figsize=(12,12))
        ax = fig.add_subplot(111, polar=True)

        # label sizes
        if big_labels:
            fs = 32
            ms = 14
            lw = 5
        else:
            fs = 16
            ms = 7
            lw = 2.5

        # loop through stars and plot
        for star in self.star_names:
            # full path of the star over the night (hidden below the altitude limit)
            alt_full = np.where(self.star_lib[star] >= self.min_zenith_angle,
                                self.star_lib[star], np.nan)
            azi_full = np.unwrap(self.star_azi[star]) # avoids a line sweeping around the plot at the 0/360 wrap
            line, = ax.plot(azi_full, alt_full, "-", linewidth=lw, label=star)

            # scheduled visits as dots (one per visit), same colour as the path
            ax.plot(self.obs_azi[star], self.obs_alt[star], "o",
                    color=line.get_color(), markersize=ms)

        # plot settings
        ax.set_title(f"Apparent Motion of stars on {self.date} between "
                     f"{self.naut_start.strftime('%H:%M:%S')} and {self.naut_end.strftime('%H:%M:%S')}"
                     f"\nLat={self.lat:.3f}°, Lon={self.lon:.3f}°, height={self.h:.0f}", fontsize=fs, va="bottom")
        ax.set_rticks([30, 45, 60, 75, 90])
        ax.set_rlabel_position(-90)  # Move radial labels away from plotted line

        ax.set_theta_offset(.5 * np.pi) # offset so north is on top
        ax.set_rlim(90, self.min_zenith_angle) # make sure 90 degrees is up at the zenith
        ax.grid(True)

        ax.set_thetagrids([0, 90, 180, 270], labels=['N', 'E', 'S', 'W'])
        ax.tick_params(axis='both', which='major', labelsize=fs)

        plt.legend(fontsize=min(24, fs))
        plt.tight_layout()
        plt.show()

    def elevation_plot(self, big_labels=False):
        # define other twilights
        sunset = self.obs.sun_set_time(self.datet, which='nearest').to_datetime()
        sunrise = self.obs.sun_rise_time(self.datet, which='next').to_datetime()

        civil_start = self.obs.twilight_evening_civil(self.datet, which='nearest').to_datetime()
        civil_end = self.obs.twilight_morning_civil(self.datet, which='next').to_datetime()

        astro_start = self.obs.twilight_evening_astronomical(self.datet, which='nearest').to_datetime()
        astro_end = self.obs.twilight_morning_astronomical(self.datet, which='next').to_datetime()

        # plotting time!
        plt.figure(figsize=(20,12))

        # label sizes
        if big_labels:
            fs = 32
            ms = 14
            lw = 5
        else:
            fs = 16
            ms = 7
            lw = 2.5

        time_full = self.observation_time.to_datetime() # full night time axis

        for star in self.star_names:
            # full path of the star over the night (hidden below the altitude limit)
            alt_full = np.where(self.star_lib[star] >= self.min_zenith_angle,
                                self.star_lib[star], np.nan)
            line, = plt.plot(time_full, alt_full, "-", linewidth=lw, label=star)

            # scheduled visits as dots (one per visit), same colour as the path
            if len(self.obs_starts[star]) > 0:
                plt.plot(self.obs_times[star].to_datetime(), self.obs_alt[star], "o",
                         color=line.get_color(), markersize=ms)

        # filling nighttime
        scale = .15
        plt.axvspan(sunset, sunrise, color="gray", alpha=scale)
        plt.axvspan(civil_start, civil_end, color="gray", alpha=scale)
        plt.axvspan(self.naut_start, self.naut_end, color="gray", alpha=scale)
        plt.axvspan(astro_start, astro_end, color="gray", alpha=scale)

        # plot settings
        plt.grid(True)
        plt.gca().xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
        plt.gca().tick_params(axis='both', which='major', labelsize=fs)
        plt.xlabel("Time (UTC)", fontsize=fs)
        plt.ylabel("Altitude", fontsize=fs)

        plt.legend(fontsize=min(24, fs))
        plt.tight_layout()
        plt.show()

    # Script generation

    def set_save_path(self, path):
        # check if path exists
        p = Path(path)
        if not p.exists():
            raise ValueError("Path does not exist on this PC")

        # save save path
        self.save_path = p

    def create_script(self, name, start_time=None, end_time=None):
        """
        Writes the schedule to a text file. Back-to-back visits to the same target
        share one OBJ/DT/RA/DEC header, followed by one EXP line per visit:

            OBJ Caph
            DT 2026:03:05:19:30:00
            RA ...
            DEC ...
            EXP 150
            EXP 150
            EXP 150

        Visits are only merged if they directly follow each other in time (the next
        visit starts exactly when the previous one ends). Any gap or other target
        in between starts a new block with its own header and DT.

        Parameters
        ----------
        name : str
            Base name of the script file.
        start_time : Time object, optional
            Skip visits starting before this time (e.g. to restart after a failure).
        end_time : Time object, optional
            Skip visits starting after this time.

        DT is the start of the first visit in a block (the slew starts here).
        """

        # check if path is set
        if self.save_path is None:
            raise ValueError("Run obj.set_save_path to set a save location first")
        if not self.schedule:
            raise ValueError("Run obj.make_schedule first (or the schedule is empty)")

        # grab current datetime, save date as YYMMDD and time as seconds
        now = datetime.now()
        date_str = now.strftime("%y%m%d")  # YYMMDD
        seconds_since_midnight = now.hour*3600 + now.minute*60 + now.second

        savename = self.save_path / f"{name}_{date_str}_{seconds_since_midnight}.txt"

        # 1) apply start/end time filter
        kept = []
        skip = 0 # outside start/end time
        for start, target, lead in self.schedule:
            t_visit = self.observation_time[start]

            # skip until start time:
            if start_time is not None and start_time > t_visit:
                skip += 1
                continue

            # skip after end time:
            if end_time is not None and end_time < t_visit:
                skip += 1
                continue

            kept.append((start, target, lead))

        # 2) group back-to-back visits of the same target into one block
        blocks = []
        for start, target, lead in kept:
            if (blocks and blocks[-1]["target"] == target
                    and blocks[-1]["end"] == start): # directly follows previous visit
                blocks[-1]["n"] += 1
            else:
                blocks.append({"target": target, "start": start, "n": 1})
            blocks[-1]["end"] = start + lead + self.star_texp[target]

        # 3) write file
        visits = {s: 0 for s in self.star_names}
        with open(savename, "w") as text_file:
            for b in blocks:
                target = b["target"]
                t_block = self.observation_time[b["start"]]

                text_file.write(f"OBJ {target}\n")
                text_file.write("DT " + t_block.strftime("%Y:%m:%d:%H:%M:%S") + "\n")
                text_file.write("RA " + self.star_ra[target].to_string(unit=u.hour, sep=':', precision=2, pad=True) + "\n")
                text_file.write("DEC " + self.star_dec[target].to_string(unit=u.deg, sep=':', precision=2, pad=True) + "\n")
                for _ in range(b["n"]):
                    text_file.write(f"EXP {self.star_texp[target]}\n")
                text_file.write("\n")
                visits[target] += b["n"]

        # print some results
        print(f"Saved {len(blocks)} target blocks ({sum(visits.values())} exposures) to {savename} "
              f"({skip} visits outside start/end time).")
        for s in self.star_names:
            print(f"  {s}: {visits[s]} exposures x {self.star_texp[s]} s")

    # FUNCTION BELOW DOES NOT WORK YET!
    def create_script_COX(self, name, filter_exp, start_time=None, end_time=None):
        # check if path is set
        if self.save_path is None:
            raise ValueError("Run obj.set_save_path to set a save location first")
        raise NotImplementedError("COX script generation is not implemented yet.")

#%% Running the class

schedule1 = SkyPlot(date="2026-03-05", t_slew=10, t_readout=1)
schedule1.min_airmass(max_airmass=3)

# observing time per visit (s), given per target
stars = {"Caph": 150, "Mizar": 300, "Polaris": 150, "Arcturus": 300, "Algol": 600}

for star, t_exp in stars.items():
    schedule1.add_star_name(star, t_exp=t_exp)

# strategy: "alternating" / "consecutive"   mode: "equal_visits" / "equal_time"
schedule1.make_schedule(cooldown=2, strategy="alternate", mode="equal_time",
                        group_size=3)
schedule1.polar_plot(big_labels=False)
schedule1.elevation_plot(big_labels=False)

#%% Testing script generator NUX

schedule1.set_save_path(r"C:\Users\alexa\Desktop\UvA Master\MSc Project\Programming\Saved Scheduling Scripts")
schedule1.create_script(name="run1")

# example of the other combinations
# schedule1.make_schedule(strategy="alternating", mode="equal_visits", cooldown=2)
# schedule1.make_schedule(strategy="consecutive", mode="equal_time")
# schedule1.make_schedule(strategy="consecutive", mode="equal_visits", visits_per_star={"Caph": 10})













