# Kepler Bonus project
The CSV file, student_catalog.csv, has a list of 4000 sources. 
Each group will be responsible for looking at 1000 unique lightcurves, as labeled (group 1, group 2, group 3). 
All groups will also be responsible for looking at an additional 1000 unique lightcurves, as labeled (common).

Use get_lightcurves.py to download the lightcurves from the csv list. 
You can run it either interactively or from the command line. 
Check the code for defaults and modify it as necessary.

    NOTE: 
    The 2000 lightcurves each group is responsible for is ~20 GB of data. 
    It takes a while (~1 hr) to download all of them.

It is possible to download them in chunks if that makes it easier. Check the code for details.

plot_lightcurve.py gives you a bare bones example of what some of the data in the fits files looks like as a light curve.
Use it to get a rough idea of how to read fits files and manipulate the data. 
You will need to play with it a lot more to do a proper analysis.
