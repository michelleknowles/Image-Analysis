# Image-Analysis
General Image analysis code used in publications (M. Knowles)
Docked Vesicle Detection (MATLAB)

MATLAB code for detecting membrane-docked vesicles in TIRF microscopy images.

Files Included

detectDockedVesicles.m
Detects docked vesicles from the red (CD63-marker) channel and quantifies associated green-channel intensity around each vesicle.

bpass.m
Bandpass filtering utility used to suppress background and enhance vesicle-sized features.

pkfnd.m
Peak detection utility used to identify vesicle candidate positions.

Requirements

MATLAB

Image Processing Toolbox (for image display and ROI operations)

Usage (Basic Example)
[dockedPositions, numVesicles, vesicleDensity, meanPAvalues] = ...
    detectDockedVesicles(redImgMatrix, greenImgMatrix, thresholdValue);

Output

The function returns:

Vesicle positions (x,y coordinates)

Total vesicle count

Vesicle density (vesicles/µm²)

Mean green-channel intensity per vesicle

It also generates summary CSV files.
