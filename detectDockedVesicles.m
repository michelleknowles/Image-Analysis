% === detectDockedVesicles.m ===
function [dockedPositions, numVesicles, vesicleDensity, meanPAvalues] = detectDockedVesicles( ...
    redImgMatrix, greenImgMatrix, thresholdValue, pixelSize, cropSize, cellMask)
% === detectDockedVesicles.m ===
%
% PURPOSE
%   Detect membrane-docked vesicles in TIRF microscopy images using
%   fixed intensity and size criteria, and quantify associated
%   protein (e.g., PA sensor) intensity around each vesicle.
%
% OVERVIEW
%   1) Detect vesicle positions from the first frame of the red
%      (fusion marker) image stack using bandpass filtering and
%      peak finding.
%   2) Optionally restrict detections to within a cell mask.
%   3) Compute docked-vesicle count and vesicle density.
%   4) Extract mean protein intensity from defined ROIs
%      (circle, square, annulus) around each vesicle.
%
% INPUTS
%   redImgMatrix    - 3D matrix [rows x cols x frames]
%                     Red-channel image stack used for vesicle detection
%
%   greenImgMatrix  - 3D matrix [rows x cols x frames]
%                     Green-channel image stack used for protein
%                     intensity quantification
%
%   thresholdValue  - Vesicle detection threshold.
%                     If <= 1, interpreted as a fraction of the
%                     maximum red-channel intensity.
%                     If > 1, interpreted as an absolute intensity value.
%
%   pixelSize       - Pixel size in microns (default = 0.108 µm)
%
%   cropSize        - Size (pixels) of square region extracted
%                     around each vesicle (default = 25)
%
%   cellMask        - (Optional) binary mask defining the cell area.
%                     Vesicles outside the mask are excluded.
%
% OUTPUTS
%   dockedPositions - Nx2 array of (x,y) pixel coordinates of detected
%                     docked vesicles
%
%   numVesicles     - Total number of detected docked vesicles
%
%   vesicleDensity  - Vesicle density (vesicles per µm^2), computed
%                     using the provided cell mask if available
%
%   meanPAvalues    - Structure containing mean green-channel
%                     intensities for each vesicle:
%                       .circle   : r ≤ 3 pixels
%                       .square   : full crop region
%                       .annulus  : 4 ≤ r ≤ 7 pixels
%
% FILE OUTPUTS
%   - MeanPAIntensitySummary.csv
%   - DockedVesicleSummary.csv
%   - detectDockedVesicles_Workspace.mat
%   - DetectedVesiclesOverlay.tif (for visual verification)
%
% DEPENDENCIES
%   Requires the following external/helper functions:
%     - bpass.m
%     - pkfnd.m
%
% NOTES
%   - Vesicles are detected from the first frame only, consistent
%     with docked-vesicle analysis in the manuscript.
%   - Threshold optimization was performed during method development
%     and is not included here.
% 2025-07-20



% Handle default arguments
if nargin < 6, cellMask = []; end
if nargin < 5, cropSize = 25; end
if nargin < 4, pixelSize = 0.108; end

[numRows, numCols, numFrames] = size(redImgMatrix);

% Threshold conversion if given as percentage
if thresholdValue <= 1
    threshold = thresholdValue * max(redImgMatrix(:));
else
    threshold = thresholdValue;
end

% --- Detect vesicles on the first frame only ---
currentRedImg = redImgMatrix(:, :, 1);
bR = bpass(currentRedImg, 1, 13);
pk = pkfnd(bR, threshold, 5);
intensities = currentRedImg(sub2ind(size(currentRedImg), pk(:,2), pk(:,1)));
pk = pk(intensities > 0.05 * max(currentRedImg(:)), :);

% --- Apply cell mask filtering if provided ---
if ~isempty(cellMask)
    roundedPk = round(pk);
    validMask = roundedPk(:,1) > 0 & roundedPk(:,1) <= numCols & ...
                roundedPk(:,2) > 0 & roundedPk(:,2) <= numRows;
    roundedPk = roundedPk(validMask, :);
    linearIdx = sub2ind([numRows, numCols], roundedPk(:,2), roundedPk(:,1));
    insideMask = cellMask(linearIdx) > 0;
    pk = roundedPk(insideMask, :);
end

% Visualize and save detected vesicles overlay (tight TIFF + editable FIG)
if ~isempty(pk)

    %% -------- Red channel overlay --------
    fig = figure('Visible','off', 'Units','pixels');
    imshow(currentRedImg, []); hold on;
    viscircles(pk, 5 * ones(size(pk,1),1), 'Color','r','LineWidth',0.5);

    axis image off;
    set(gca, 'Units','normalized', 'Position',[0 0 1 1]);
    set(fig, 'Position',[100 100 size(currentRedImg,2) size(currentRedImg,1)]);

    savefig(fig, 'DetectedVesiclesOverlay_Red.fig');  % editable
    exportgraphics(gca, 'DetectedVesiclesOverlay_Red.tif', 'Resolution', 300); % tight
    close(fig);

    %% -------- Green channel overlay --------
    greenFrame = greenImgMatrix(:,:,1);

    fig = figure('Visible','off', 'Units','pixels');
    imshow(greenFrame, []); hold on;
    viscircles(pk, 5 * ones(size(pk,1),1), 'Color','r','LineWidth',0.5);

    axis image off;
    set(gca, 'Units','normalized', 'Position',[0 0 1 1]);
    set(fig, 'Position',[100 100 size(greenFrame,2) size(greenFrame,1)]);

    savefig(fig, 'DetectedVesiclesOverlay_Green.fig'); % editable
    exportgraphics(gca, 'DetectedVesiclesOverlay_Green.tif', 'Resolution', 300); % tight
    close(fig);

end

% Save all detected positions
allCoords = pk;
roundedCoords = round(allCoords);
uniqueCoords = unique(roundedCoords, 'rows');
dockedPositions = uniqueCoords;
numVesicles = size(dockedPositions, 1);

% Compute vesicle density using mask if available
if ~isempty(cellMask)
    cellArea_um2 = sum(cellMask(:)) * pixelSize^2;
else
    cellArea_um2 = (numRows * numCols) * pixelSize^2;
end
vesicleDensity = numVesicles / cellArea_um2;

fprintf('Total docked vesicles: %d\n', numVesicles);
fprintf('Estimated vesicle density: %.2f vesicles/\x03bcm^2\n', vesicleDensity);

% Extract mean PA intensity around each vesicle
halfCrop = floor(cropSize / 2);
meanPAvalues.circle = zeros(numVesicles, 1);
meanPAvalues.square = zeros(numVesicles, 1);
meanPAvalues.annulus = zeros(numVesicles, 1);

for i = 1:numVesicles
    x = round(dockedPositions(i,1));
    y = round(dockedPositions(i,2));

    xRange = max(1, x - halfCrop):min(numCols, x + halfCrop);
    yRange = max(1, y - halfCrop):min(numRows, y + halfCrop);

    proteinCrop = greenImgMatrix(yRange, xRange, :);

    centerX = round(size(proteinCrop,2)/2);
    centerY = round(size(proteinCrop,1)/2);
    [xx, yy] = meshgrid(1:size(proteinCrop,2), 1:size(proteinCrop,1));

    roiCircle = sqrt((xx - centerX).^2 + (yy - centerY).^2) <= 3;
    roiSquare = true(size(proteinCrop,1), size(proteinCrop,2));
    r = sqrt((xx - centerX).^2 + (yy - centerY).^2);
    roiAnnulus = r >= 4 & r <= 7;

    roi3D_circle = repmat(roiCircle, 1, 1, size(proteinCrop,3));
    roi3D_square = repmat(roiSquare, 1, 1, size(proteinCrop,3));
    roi3D_annulus = repmat(roiAnnulus, 1, 1, size(proteinCrop,3));

    meanPAvalues.circle(i)  = mean(proteinCrop(roi3D_circle), 'omitnan');
    meanPAvalues.square(i)  = mean(proteinCrop(roi3D_square), 'omitnan');
    meanPAvalues.annulus(i) = mean(proteinCrop(roi3D_annulus), 'omitnan');
end

% Save PA intensity summary
T = table((1:numVesicles)', meanPAvalues.circle, meanPAvalues.square, meanPAvalues.annulus, ...
    'VariableNames', {'VesicleID', 'MeanPA_Circle', 'MeanPA_Square', 'MeanPA_Annulus'});
writetable(T, 'MeanPAIntensitySummary.csv');

% Save vesicle count and density summary
summaryTable = table(thresholdValue, numVesicles, vesicleDensity, ...
    'VariableNames', {'Threshold', 'NumVesicles', 'VesicleDensity'});
writetable(summaryTable, 'DockedVesicleSummary.csv');

% Save workspace
save('detectDockedVesicles_Workspace.mat');

end