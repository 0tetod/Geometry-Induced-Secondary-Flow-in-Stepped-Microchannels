%% One-pitch averaged transverse VELOCITY field
% True velocity-field version:
% - Each tracer vector is converted BEFORE binning:
%       Vy = DeltaY / DeltaT
%       Vz = DeltaZ / DeltaT
% - Velocity components are converted from um/s to mm/s.
% - Median Vy and Vz are calculated in each 2 x 2 um bin.
% - Arrow direction and relative length therefore represent velocity.
% - Main figure and scale arrow are exported separately.
% - No grid, ticks, labels, or title; channel box only.
% - Outputs are saved in a separate folder at >=300 DPI.

clear; clc; close all;

%% ======================== USER SETTINGS ================================
csvFile = "Particle Evaluation X0.csv";

% Repeated step geometry
pitch = 1040;          % [um]
firstPlane = 500;      % [um]
lastPlane  = 30000;    % [um]

% Channel cross-section
yRange = [0 80];       % [um]
zRange = [0 43];       % [um]

% Binning resolution
yBinSize = 2;          % [um]
zBinSize = 2;          % [um]
minSamplesPerBin = 2;  % lower if you want more near-wall arrows

% Display density
plotEveryY = 1;        % 1 = show every valid bin
plotEveryZ = 1;

% Center split gap
splitY = 40;           % [um]
centerGapWidth = 2;    % [um]

% Near-wall display margin
displayMarginY = 0;    % [um]
displayMarginZ = 0;    % [um]

% Numerical jump rejection
jumpAbsMin = 10;       % [um per saved time step]
jumpMADFactor = 8;
rejectNumericalJumps = true;

% Velocity display scaling
% Velocity is calculated in mm/s.
% arrowScale converts velocity magnitude to displayed length:
%     displayed arrow length [um] = velocity [mm/s] * arrowScale
arrowScale = 0.3;      % [displayed um per mm/s]

% Optional velocity clipping for display only
% 100 = no clipping
clipPercentile = 100;

% Arrow appearance
shaftLineWidth = 1.2;
headLengthFraction = 0.32;
headWidthToLength = 0.9;
minHeadLength = 0.18;        % [displayed um]
maxHeadLength = 1.25;        % [displayed um]
minArrowLengthToDraw = 0.03; % [displayed um]

% Channel box appearance
boxLineWidth = 1.5;

% Colors
leftColor  = [0.12 0.30 0.75];
rightColor = [0.90 0.22 0.17];

% Separate velocity scale arrow
scaleVelocityValue = 30;     % [mm/s]
scaleTextFontSize = 10;

% Scale-arrow position in the transparent overlay
scaleX = 66;                 % [um]
scaleZ = 3;                  % [um]

% Figure/export settings
figurePosition = [100 100 1000 520];
outputFolder = "one_pitch_velocity_field_output";

% Must be >=300
exportDPI = 600;

% Output filenames
mainPNG  = "one_pitch_velocity_field.png";
mainTIFF = "one_pitch_velocity_field.tif";
mainSVG  = "one_pitch_velocity_field.svg";

scaleOverlayPNG = "velocity_scale_overlay_30mm_s.png";
scaleOverlaySVG = "velocity_scale_overlay_30mm_s.svg";

binnedCSV = "one_pitch_binned_velocity.csv";
rawCSV = "one_pitch_raw_velocity.csv";
summaryTXT = "one_pitch_velocity_summary.txt";

%% ===================== CREATE OUTPUT FOLDER ============================
if exportDPI < 300
    error("exportDPI must be 300 or higher.");
end

if ~isfolder(outputFolder)
    mkdir(outputFolder);
end

fprintf("Output folder: %s\n", fullfile(pwd, outputFolder));
fprintf("Raster export resolution: %d DPI\n", exportDPI);

%% ========================= READ COMSOL CSV =============================
M = readmatrix(csvFile, "NumHeaderLines", 5);
M = M(:, ~all(isnan(M), 1));

if size(M, 2) < 4
    error("The CSV does not contain enough numeric columns.");
end

time = M(:, 1);
nDataColumns = size(M, 2) - 1;

if mod(nDataColumns, 3) ~= 0
    error(["Expected 3 equal particle blocks (qx, qy, qz), but the ", ...
           "number of columns after Time is not divisible by 3."]);
end

nParticles = nDataColumns / 3;

qx = M(:, 2 : 1 + nParticles);
qy = M(:, 2 + nParticles : 1 + 2*nParticles);
qz = M(:, 2 + 2*nParticles : 1 + 3*nParticles);

fprintf("Loaded %d time points and %d particles.\n", ...
    numel(time), nParticles);

%% ===================== DETECT NUMERICAL JUMPS ==========================
dyStep = diff(qy, 1, 1);
dzStep = diff(qz, 1, 1);
drStep = hypot(dyStep, dzStep);

jumpMask = false(size(drStep));

for p = 1:nParticles
    values = drStep(:, p);
    values = values(isfinite(values));

    if isempty(values)
        continue;
    end

    medValue = median(values);
    madValue = median(abs(values - medValue));
    robustSigma = 1.4826 * madValue;

    threshold = max( ...
        jumpAbsMin, ...
        medValue + jumpMADFactor * robustSigma);

    jumpMask(:, p) = ...
        isfinite(drStep(:, p)) & drStep(:, p) > threshold;
end

fprintf("Detected %d candidate jump segments.\n", nnz(jumpMask));

%% ================= ONE-PITCH VELOCITY CALCULATION ======================
maxAvailableX = max(qx(:), [], "omitnan");
lastUsablePlane = min(lastPlane, maxAvailableX - pitch);

if lastUsablePlane < firstPlane
    error("No complete one-pitch interval is available in the CSV.");
end

startPlanes = firstPlane : pitch : lastUsablePlane;

% Record columns:
% 1  Y_start_um
% 2  Z_start_um
% 3  DeltaY_um
% 4  DeltaZ_um
% 5  DeltaT_s
% 6  Vy_um_s
% 7  Vz_um_s
% 8  Vy_mm_s
% 9  Vz_mm_s
% 10 ParticleID
% 11 X_start_um
% 12 Time_start_s
% 13 Time_end_s
records = zeros(0, 13);

for xStart = startPlanes
    xEnd = xStart + pitch;

    for p = 1:nParticles
        [y0, z0, t0, upperIndex0, ok0] = interpolateParticleAtX( ...
            qx(:, p), qy(:, p), qz(:, p), time, xStart);

        [y1, z1, t1, upperIndex1, ok1] = interpolateParticleAtX( ...
            qx(:, p), qy(:, p), qz(:, p), time, xEnd);

        if ~(ok0 && ok1) || upperIndex1 <= upperIndex0
            continue;
        end

        if rejectNumericalJumps
            firstSegment = max(1, upperIndex0 - 1);
            lastSegment = min(size(jumpMask, 1), upperIndex1 - 1);

            if firstSegment <= lastSegment && ...
                    any(jumpMask(firstSegment:lastSegment, p))
                continue;
            end
        end

        dY = y1 - y0;       % [um]
        dZ = z1 - z0;       % [um]
        dT = t1 - t0;       % [s]

        if ~all(isfinite([y0, z0, dY, dZ, dT])) || dT <= 0
            continue;
        end

        vY_um_s = dY / dT;  % [um/s]
        vZ_um_s = dZ / dT;  % [um/s]

        vY_mm_s = vY_um_s / 1000;  % [mm/s]
        vZ_mm_s = vZ_um_s / 1000;  % [mm/s]

        records(end+1, :) = [ ...
            y0, z0, ...
            dY, dZ, dT, ...
            vY_um_s, vZ_um_s, ...
            vY_mm_s, vZ_mm_s, ...
            p, xStart, t0, t1]; %#ok<SAGROW>
    end
end

if isempty(records)
    error("No valid one-pitch velocity vectors were found.");
end

fprintf("Retained %d valid one-pitch velocity vectors.\n", ...
    size(records, 1));

%% ====================== TRANSIT-TIME SUMMARY ===========================
transitTime = records(:, 5);

medianTransitTime = median(transitTime, "omitnan");
meanTransitTime = mean(transitTime, "omitnan");
minTransitTime = min(transitTime);
maxTransitTime = max(transitTime);

fprintf("Median one-pitch transit time: %.6f s (%.3f ms)\n", ...
    medianTransitTime, medianTransitTime * 1e3);

%% ====================== SPATIAL VELOCITY BINNING =======================
yEdges = makeEdges(yRange, yBinSize);
zEdges = makeEdges(zRange, zBinSize);

yCenters = (yEdges(1:end-1) + yEdges(2:end)) / 2;
zCenters = (zEdges(1:end-1) + zEdges(2:end)) / 2;
[Y, Z] = meshgrid(yCenters, zCenters);

VY = nan(size(Y));          % median Vy [mm/s]
VZ = nan(size(Z));          % median Vz [mm/s]
sampleCount = zeros(size(Y));

yBin = discretize(records(:, 1), yEdges);
zBin = discretize(records(:, 2), zEdges);

for iz = 1:numel(zCenters)
    for iy = 1:numel(yCenters)
        selected = (yBin == iy) & (zBin == iz);
        nSelected = nnz(selected);

        if nSelected >= minSamplesPerBin
            % IMPORTANT:
            % Median is applied AFTER converting each tracer to velocity.
            VY(iz, iy) = median(records(selected, 8), "omitnan");
            VZ(iz, iy) = median(records(selected, 9), "omitnan");
            sampleCount(iz, iy) = nSelected;
        end
    end
end

validBins = isfinite(VY) & isfinite(VZ);

if ~any(validBins(:))
    error("No valid spatial velocity bins were generated.");
end

%% =================== OPTIONAL DISPLAY-ONLY CLIPPING ====================
VYplot = VY;
VZplot = VZ;

velocityMagnitude = hypot(VY(validBins), VZ(validBins));

if ~isempty(velocityMagnitude) && clipPercentile < 100
    sortedMagnitude = sort(velocityMagnitude);

    idx = max(1, min( ...
        numel(sortedMagnitude), ...
        round((clipPercentile / 100) * numel(sortedMagnitude))));

    clipValue = sortedMagnitude(idx);

    localMagnitude = hypot(VY, VZ);
    scaleFactor = ones(size(VY));

    nonzero = validBins & localMagnitude > 0;
    scaleFactor(nonzero) = ...
        min(1, clipValue ./ localMagnitude(nonzero));

    VYplot = VY .* scaleFactor;
    VZplot = VZ .* scaleFactor;
end

% Convert velocity [mm/s] to displayed arrow length [um].
% Relative velocity magnitudes are preserved.
Uplot = arrowScale * VYplot;
Wplot = arrowScale * VZplot;

%% ======================= DISPLAY MASK / DENSITY ========================
densityMask = false(size(validBins));
densityMask(1:plotEveryZ:end, 1:plotEveryY:end) = true;

wallMask = ...
    Y >= yRange(1) + displayMarginY & ...
    Y <= yRange(2) - displayMarginY & ...
    Z >= zRange(1) + displayMarginZ & ...
    Z <= zRange(2) - displayMarginZ;

if centerGapWidth > 0
    centerMask = abs(Y - splitY) >= centerGapWidth / 2;
else
    centerMask = true(size(Y));
end

plotMask = validBins & densityMask & wallMask & centerMask;

fprintf("Plotting %d velocity arrows.\n", nnz(plotMask));

%% ======================== MAIN VELOCITY FIGURE =========================
mainFig = figure( ...
    "Color", "w", ...
    "Position", figurePosition);

mainAx = axes(mainFig);
hold(mainAx, "on");

drawMagnitudeArrows( ...
    mainAx, ...
    Y(plotMask), Z(plotMask), ...
    Uplot(plotMask), Wplot(plotMask), ...
    splitY, leftColor, rightColor, ...
    shaftLineWidth, ...
    headLengthFraction, headWidthToLength, ...
    minHeadLength, maxHeadLength, ...
    minArrowLengthToDraw);

% Box only
axis(mainAx, "equal");
xlim(mainAx, yRange);
ylim(mainAx, zRange);

box(mainAx, "on");
grid(mainAx, "off");

mainAx.XTick = [];
mainAx.YTick = [];
mainAx.XColor = "k";
mainAx.YColor = "k";
mainAx.LineWidth = boxLineWidth;

xlabel(mainAx, "");
ylabel(mainAx, "");
title(mainAx, "");

drawnow;

% High-resolution raster exports
exportgraphics( ...
    mainFig, ...
    fullfile(outputFolder, mainPNG), ...
    "Resolution", exportDPI, ...
    "BackgroundColor", "white");

exportgraphics( ...
    mainFig, ...
    fullfile(outputFolder, mainTIFF), ...
    "Resolution", exportDPI, ...
    "BackgroundColor", "white");

% Vector export
exportgraphics( ...
    mainFig, ...
    fullfile(outputFolder, mainSVG), ...
    "ContentType", "vector");

%% ================= SEPARATE TRANSPARENT SCALE OVERLAY ==================
% Same figure size, axes position, axis limits, and axis aspect ratio.
% Therefore it matches the main figure when placed at exactly the same size.

scaleFig = figure( ...
    "Color", "none", ...
    "Position", figurePosition);

scaleAx = axes(scaleFig);
hold(scaleAx, "on");

scaleAx.Position = mainAx.Position;

axis(scaleAx, "equal");
xlim(scaleAx, yRange);
ylim(scaleAx, zRange);

scaleAx.XTick = [];
scaleAx.YTick = [];
scaleAx.Visible = "off";
scaleAx.Color = "none";

% Displayed scale-arrow length:
% scaleVelocityValue [mm/s] * arrowScale [um per mm/s]
scaleDisplayLength = scaleVelocityValue * arrowScale;

drawSingleArrow( ...
    scaleAx, ...
    scaleX, scaleZ, ...
    scaleDisplayLength, 0, ...
    [0 0 0], ...
    shaftLineWidth, ...
    headLengthFraction, headWidthToLength, ...
    minHeadLength, maxHeadLength);

text( ...
    scaleAx, ...
    scaleX + 0.5 * scaleDisplayLength, ...
    scaleZ - 1.0, ...
    sprintf("%g mm/s", scaleVelocityValue), ...
    "HorizontalAlignment", "center", ...
    "VerticalAlignment", "top", ...
    "FontSize", scaleTextFontSize, ...
    "Color", "k");

drawnow;

exportgraphics( ...
    scaleFig, ...
    fullfile(outputFolder, scaleOverlayPNG), ...
    "Resolution", exportDPI, ...
    "BackgroundColor", "none");

exportgraphics( ...
    scaleFig, ...
    fullfile(outputFolder, scaleOverlaySVG), ...
    "ContentType", "vector", ...
    "BackgroundColor", "none");

%% ============================== EXPORT DATA ============================
binnedTable = table( ...
    Y(validBins), ...
    Z(validBins), ...
    VY(validBins), ...
    VZ(validBins), ...
    hypot(VY(validBins), VZ(validBins)), ...
    sampleCount(validBins), ...
    "VariableNames", { ...
        "Y_um", ...
        "Z_um", ...
        "Vy_mm_s", ...
        "Vz_mm_s", ...
        "VelocityMagnitude_mm_s", ...
        "N_samples"});

rawTable = array2table( ...
    records, ...
    "VariableNames", { ...
        "Y_start_um", ...
        "Z_start_um", ...
        "DeltaY_um", ...
        "DeltaZ_um", ...
        "DeltaT_s", ...
        "Vy_um_s", ...
        "Vz_um_s", ...
        "Vy_mm_s", ...
        "Vz_mm_s", ...
        "ParticleID", ...
        "X_start_um", ...
        "Time_start_s", ...
        "Time_end_s"});

writetable( ...
    binnedTable, ...
    fullfile(outputFolder, binnedCSV));

writetable( ...
    rawTable, ...
    fullfile(outputFolder, rawCSV));

%% ============================ SUMMARY TXT ==============================
summaryPath = fullfile(outputFolder, summaryTXT);
fid = fopen(summaryPath, "w");

if fid == -1
    warning("Could not create summary text file.");
else
    binnedSpeed = hypot(VY(validBins), VZ(validBins));

    fprintf(fid, "One-pitch averaged transverse velocity field\n");
    fprintf(fid, "===========================================\n\n");

    fprintf(fid, "Particle count                  : %d\n", nParticles);
    fprintf(fid, "Repeated step pitch             : %.3f um\n", pitch);
    fprintf(fid, "Number of starting planes       : %d\n", numel(startPlanes));
    fprintf(fid, "Valid raw velocity records      : %d\n", size(records, 1));
    fprintf(fid, "Valid plotted velocity bins     : %d\n\n", nnz(plotMask));

    fprintf(fid, "Median transit time             : %.9f s\n", medianTransitTime);
    fprintf(fid, "Median transit time             : %.6f ms\n", medianTransitTime*1e3);
    fprintf(fid, "Mean transit time               : %.9f s\n", meanTransitTime);
    fprintf(fid, "Minimum transit time            : %.9f s\n", minTransitTime);
    fprintf(fid, "Maximum transit time            : %.9f s\n\n", maxTransitTime);

    fprintf(fid, "Median binned speed             : %.6f mm/s\n", ...
        median(binnedSpeed, "omitnan"));
    fprintf(fid, "Mean binned speed               : %.6f mm/s\n", ...
        mean(binnedSpeed, "omitnan"));
    fprintf(fid, "Maximum binned speed            : %.6f mm/s\n\n", ...
        max(binnedSpeed));

    fprintf(fid, "Velocity display scale          : %.6f displayed um per mm/s\n", ...
        arrowScale);
    fprintf(fid, "Scale arrow value               : %.6f mm/s\n", ...
        scaleVelocityValue);
    fprintf(fid, "Scale arrow displayed length    : %.6f um\n", ...
        scaleDisplayLength);

    fclose(fid);
end

fprintf("Saved %s\n", fullfile(outputFolder, mainPNG));
fprintf("Saved %s\n", fullfile(outputFolder, mainTIFF));
fprintf("Saved %s\n", fullfile(outputFolder, mainSVG));
fprintf("Saved %s\n", fullfile(outputFolder, scaleOverlayPNG));
fprintf("Saved %s\n", fullfile(outputFolder, scaleOverlaySVG));
fprintf("Saved %s\n", fullfile(outputFolder, binnedCSV));
fprintf("Saved %s\n", fullfile(outputFolder, rawCSV));
fprintf("Saved %s\n", summaryPath);

%% =========================== LOCAL FUNCTIONS ===========================
function [yc, zc, tc, upperIndex, ok] = interpolateParticleAtX( ...
        x, y, z, t, xPlane)
% Find the first valid trajectory segment crossing x = xPlane and
% linearly interpolate y, z, and time at the crossing.

    yc = NaN;
    zc = NaN;
    tc = NaN;
    upperIndex = NaN;
    ok = false;

    validPair = ...
        isfinite(x(1:end-1)) & isfinite(x(2:end)) & ...
        isfinite(y(1:end-1)) & isfinite(y(2:end)) & ...
        isfinite(z(1:end-1)) & isfinite(z(2:end)) & ...
        isfinite(t(1:end-1)) & isfinite(t(2:end)) & ...
        x(1:end-1) <= xPlane & ...
        x(2:end) >= xPlane & ...
        x(2:end) > x(1:end-1);

    lowerIndex = find(validPair, 1, "first");

    if isempty(lowerIndex)
        return;
    end

    upperIndex = lowerIndex + 1;

    x1 = x(lowerIndex);
    x2 = x(upperIndex);

    alpha = (xPlane - x1) / (x2 - x1);

    yc = y(lowerIndex) + ...
        alpha * (y(upperIndex) - y(lowerIndex));

    zc = z(lowerIndex) + ...
        alpha * (z(upperIndex) - z(lowerIndex));

    tc = t(lowerIndex) + ...
        alpha * (t(upperIndex) - t(lowerIndex));

    ok = all(isfinite([yc, zc, tc]));
end

function edges = makeEdges(rangeValue, binSize)
% Create bin edges and force the exact upper limit to be included.

    edges = rangeValue(1) : binSize : rangeValue(2);

    if edges(end) < rangeValue(2)
        edges(end+1) = rangeValue(2);
    elseif edges(end) > rangeValue(2)
        edges(end) = rangeValue(2);
    end
end

function drawMagnitudeArrows( ...
        ax, X, Y, U, V, splitY, leftColor, rightColor, ...
        shaftLineWidth, headLengthFraction, headWidthToLength, ...
        minHeadLength, maxHeadLength, minArrowLengthToDraw)
% Draw custom arrows while preserving supplied vector magnitudes.

    for k = 1:numel(X)
        x0 = X(k);
        y0 = Y(k);
        u = U(k);
        v = V(k);

        displayedLength = hypot(u, v);

        if ~isfinite(displayedLength) || ...
                displayedLength < minArrowLengthToDraw
            continue;
        end

        if x0 < splitY
            color = leftColor;
        else
            color = rightColor;
        end

        drawSingleArrow( ...
            ax, x0, y0, u, v, color, ...
            shaftLineWidth, ...
            headLengthFraction, headWidthToLength, ...
            minHeadLength, maxHeadLength);
    end
end

function drawSingleArrow( ...
        ax, x0, y0, u, v, color, ...
        shaftLineWidth, headLengthFraction, headWidthToLength, ...
        minHeadLength, maxHeadLength)
% Draw one custom arrow from (x0,y0) with components (u,v).

    arrowLength = hypot(u, v);

    if ~isfinite(arrowLength) || arrowLength <= 0
        return;
    end

    direction = [u, v] / arrowLength;
    perpendicular = [-direction(2), direction(1)];

    headLength = headLengthFraction * arrowLength;
    headLength = min( ...
        maxHeadLength, ...
        max(minHeadLength, headLength));

    % Prevent the arrow head from exceeding the full arrow.
    headLength = min(headLength, 0.75 * arrowLength);
    headWidth = headWidthToLength * headLength;

    tip = [x0 + u, y0 + v];
    headBaseCenter = tip - headLength * direction;

    headLeft = ...
        headBaseCenter + 0.5 * headWidth * perpendicular;

    headRight = ...
        headBaseCenter - 0.5 * headWidth * perpendicular;

    % Shaft
    plot( ...
        ax, ...
        [x0, headBaseCenter(1)], ...
        [y0, headBaseCenter(2)], ...
        "Color", color, ...
        "LineWidth", shaftLineWidth);

    % Filled triangular head
    patch( ...
        ax, ...
        [tip(1), headLeft(1), headRight(1)], ...
        [tip(2), headLeft(2), headRight(2)], ...
        color, ...
        "EdgeColor", color);
end
