// To-do: Write function that that waits for camera to cool down.

// Plan document location
var fileName = "sun_260303_49328.txt";

// Logging functionality
var fso = new ActiveXObject("Scripting.FileSystemObject");

// Create a unique log file per run
function getLogFileName() {
    var d = new Date();
    function pad(n) { return (n < 10 ? "0" + n : n); }

    return "C:\\DATA\\Logs\\NUX_script_log_" +
        d.getFullYear() + "-" +
        pad(d.getMonth() + 1) + "-" +
        pad(d.getDate()) + "_" +
        pad(d.getHours()) + "-" +
        pad(d.getMinutes()) + "-" +
        pad(d.getSeconds()) +
        ".txt";
}

var logFile = getLogFileName();

// Logging function
function log(msg) {
    WScript.Echo(msg);
    var f = fso.OpenTextFile(logFile, 8, true);
    var now = new Date();
    f.WriteLine(now + " - " + msg);  // raw date string
    f.Close();
}

log("Log file created!")

// Padding function
function pad(n) {
    return (n < 10 ? "0" + n : n);
}

// Grab current date
var d = new Date();

// Day folder
var dayFolder = "C:\\DATA\\" +
    d.getFullYear() +
    pad(d.getMonth() + 1) +
    pad(d.getDate()) + "\\";

// Run folder (inside day folder)
var runFolder = dayFolder +
    pad(d.getHours()) +
    pad(d.getMinutes()) +
    pad(d.getSeconds()) + "\\";

// Create day folder if needed
if (!fso.FolderExists(dayFolder)) {
    fso.CreateFolder(dayFolder);
    log("Day folder created: " + dayFolder);
}

// Create run folder if needed
if (!fso.FolderExists(runFolder)) {
    fso.CreateFolder(runFolder);
    log("Run folder created: " + runFolder);
}

var saveFolder = runFolder;

// Trim function
function trim(s) {
    return s.replace(/^\s+|\s+$/g, "");
}

// Wait until a specific time (HH:MM:SS), handling midnight and slow edge cases
function waitUntil(targetYear, targetMonth, targetDay, targetHour, targetMinute, targetSecond) {
    var now = new Date();

    // Target today
    var target = new Date(
        targetYear,
        targetMonth,
        targetDay,
        targetHour,
        targetMinute,
        targetSecond
    );

    // Find time difference
    var diff = target - now;

    // If the target is still ahead of now, wait
    if (diff > 0) {
        // In MaxIm DL:
        // Util.WaitForMilliseconds(diff);

        // For testing with cscript:
        log("Waiting for " + diff + " seconds.");
        WScript.Sleep(diff);
    }
    // If target <= now, we skip waiting (telescope already past target)
}

// Start of interpreter
log("Functions loaded successfully!")

// Open the plan file
var fso = new ActiveXObject("Scripting.FileSystemObject");
// var file = fso.OpenTextFile("C:\\Users\\alexa\\Desktop\\UvA Master\\MSc Project\\Programming\\Saved Scheduling Scripts\\" + fileName); // adjust path
var file = fso.OpenTextFile("C:\\DATA\\Sequences\\Schedules\\" + fileName); // adjust path

log("Schedule found!")

// Variables to store all targets
var observations = [];
var current = null;

// Looping through file
while (!file.AtEndOfStream) {
    // var line = file.ReadLine().trim();
    var line = trim(file.ReadLine());
    if (line == "") continue;   // skip blank lines

    var parts = line.split(" ");

    if (parts[0] == "OBJ") {
        // save previous object
        if (current != null) {
            observations.push(current);
        }

        // start new object
        current = {
            objectName: parts[1],
            obsDate: null,
            ra: null,
            dec: null,
            exposures: []
        };
    }

    else if (parts[0] == "DT") {
        var t = parts[1].split(":");
        // year, month-1, day, hour, minute, second
        current.obsDate = new Date(
            parseInt(t[0]),
            parseInt(t[1]) - 1,
            parseInt(t[2]),
            parseInt(t[3]),
            parseInt(t[4]),
            parseInt(t[5])
        );
    }
    
    else if (parts[0] == "RA") {
        var r = parts[1].split(":");
        current.ra = parseFloat(r[0]) +
             parseFloat(r[1]) / 60 +
             parseFloat(r[2]) / 3600;
    }

    else if (parts[0] == "DEC") {
        var d = parts[1].split(":");
        var sign = 1;
        if (d[0].charAt(0) == "-") sign = -1;

        current.dec = sign * (
            Math.abs(parseFloat(d[0])) +
            parseFloat(d[1]) / 60 +
            parseFloat(d[2]) / 3600
        );
    }

    else if (parts[0] == "EXP") {
        current.exposures.push(parseFloat(parts[1]));
    }
}

// Push last object
if (current != null) {
    observations.push(current);
}

// Close file
file.Close();

// Logging if successful
log("Schedule loaded successfully!")
log("Number of targets in schedule: " + observations.length);

// Create MaxIm DL application object, unused
// var app = new ActiveXObject("MaxIm.Application");

// Create MaxIm DL camera object
try {
    var cam = new ActiveXObject("MaxIm.CCDCamera");
    WScript.Sleep(2000);
    log("Camera connected successfully!")
} catch(e) {
    log("CRASH! Error description: " + e.description + ", Number: " + e.number);
    log("You may have to disconnect the camera in MaxIm DL's GUI.")
}

// Linking camera
try {
    log("Attempting to link camera...");
    
    cam.LinkEnabled = true;
    WScript.Sleep(3000); // Give driver time to initialize

    log("cam LinkEnabled: " + cam.LinkEnabled);

    if (!cam.LinkEnabled) {
        log("Failed to connect to camera.");
    } else {
        cam.CoolerOn = true;
        log("Cooler enabled.");
    }

} catch(e) {
    log("CRASH! Error description: " + e.description + ", Number: " + e.number);
}

// Create ASCOM telescope object and connect the telescope
var Telescope = null;

try {
    Telescope = new ActiveXObject("ASCOM.tenmicron_mount.Telescope");
    Telescope.Connected = true;
    log("Telescope connected successfully!");
} catch(e) {
    log("CRASH! Error description: " + e.description + ", Number: " + e.number);
}

// Wait until the telescope is fully connected
while (!Telescope.Connected) {
    WScript.Sleep(500); // Sleep for 500 ms
}

// Loop through all observations
for (var i = 0; i < observations.length; i++) {
    var obs = observations[i];

    WScript.Echo("Slewing to: " + obs.objectName +
                 " RA: " + obs.ra + " DEC: " + obs.dec);

    // Slew to coordinates (RA, Dec)
    try {
        Telescope.SlewToCoordinates(obs.ra, obs.dec);

        // Wait until slew is complete
        while (Telescope.Slewing) {
            WScript.Sleep(1000);  // 1 second
        }

        // Log success
        log("Slew complete for: " + obs.objectName);

    } catch(e) {
        log("CRASH! Error description: " + e.description + ", Number: " + e.number);
        continue; // Skip if below horizon or could not slew for other reason
    }

    // Wait until the observation datetime
    var dt = obs.obsDate;
    waitUntil(
        dt.getFullYear(),
        dt.getMonth(),       // JS months are 0-based
        dt.getDate(),
        dt.getHours(),
        dt.getMinutes(),
        dt.getSeconds()
    );

    // This can go once the camera part works
    WScript.Sleep(500); // pausing between slews

    // Take exposures, DOES NOT WORK YET
    for (var j = 0; j < obs.exposures.length; j++) {
        var expTime = obs.exposures[j];

        log("Starting exposure " + (j+1) +
                     " of " + obs.exposures.length +
                     " for " + obs.objectName +
                     " (" + expTime + " s)");

        // Actually exposing             
        try {

            // Starting exposure
            cam.Expose(expTime, 1, 0); // seconds, light frame, no filter

            // Sleep while exposing
            while (!cam.ImageReady) {
                WScript.Sleep(100);
            }

            log("Exposure complete!");

            // Tell MaxIm DL to save the image, should take care of image header
            var saveName = obs.objectName + (i+1) + "_exp" + (j+1) + ".fit"; 
            var fullPath = saveFolder + "\\" + saveName;
            cam.SaveImage(fullPath)

            log("Saved image: " + fullPath);

        } catch(e) {
            log("CRASH! Error description: " + e.description + ", Number: " + e.number);
        }

        log("Exposure " + (j+1) + " complete");
    }
}

log("Observing program complete!");

Telescope.Connected = false;

log("Mount successfully disconnected.");

cam.LinkEnabled = false;

log("Camera successfully disconnected.");