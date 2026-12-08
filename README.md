# Observing-Schedule-Public

SkyPlot.py provides offline, airmass.org-like functionality, while also serving as a flexible scheduler for automating Proto-NUX observations.

Example usage:

1. Initialize the class by giving a date and location. (Optional: define a telescope slewing time, default is set to 10 s.)
schedule = SkyPlot(date="2026-03-05", lon=5, lat=52, h=0)

2. Optional: define a minimum zenith angle/maximum airmass. Default is set to 30 degrees above horizon.
schedule.min_airmass(max_airmass=3)

3. Add sources and exposure times, either through SIMBAD name search (requires active internet connection), or with manual coordinates.
schedule.add_star_name("Caph", t=10)
or
schedule.add_star_coords("Caph", ra=2.29, dec=59.15, t=10)

4. Create schedule. For modes options are "alternate" and "consecutive". For strategy options are "equal_time" and "equal_visits". "alternate" also has a cooldown parameter, best left at default or total sources / 2.
schedule.make_schedule(strategy="alternate", mode="equal_time")
schedule.make_schedule(strategy="consecutive", mode="equal_visits")

5. Plot.
schedule.polar_plot()
schedule.elevation_plot()

6. Save schedule.
schedule.set_save_path(r"C:\your_path_here")
schedule.create_script(name="your_name_here")
