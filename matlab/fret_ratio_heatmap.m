% fret_ratio_heatmap.m
%
% Simplified, self-contained script that builds a "FRET-ratio vs cell-length"
% heat map from a processed babyExperiment in which cells are vertically
% stacked in mother-machine traps (here referred to as trenches).
%
% The general scheme (image loading, trap splitting, mask handling and
% background estimation) is a stripped-down version of
%   @babyTimelapse/extractCellDataMotherMachine.m
% Refer to that function if you want to add flat-field correction,
% asynchronous image pre-loading, z-stack projection options, etc. This
% script deliberately keeps to the absolute simplest case so that the
% overall logic is easy to read and customise.
%
% WHAT IT DOES
%   1. For every selected position it loads the cTimelapse and loops over all
%      processed time points.
%   2. At each time point it forms a *pixel-wise* FRET ratio image
%      (numerator channel / denominator channel) after subtracting a local
%      per-trench background from each channel. Pixels where either channel
%      sits at/below background are masked out (set to NaN) so that weak,
%      noise-dominated pixels do not contribute spurious ratios.
%   3. For every tracked cell mask it collapses the within-mask ratio to a
%      single VERTICAL PROFILE along the cell length: the mean ratio of the
%      masked pixels in each image row that the mask spans.
%   4. Each profile is tagged with the cell length (number of rows the mask
%      spans, i.e. its bounding-box height) and pooled across all cells, all
%      time points and all selected positions.
%   5. Profiles are binned by length (fixed-width bins). Within each bin every
%      profile is centred vertically and zero-padded to a common height, then
%      averaged. The result is a heat map: columns = increasing cell length,
%      rows = centred offset within the cell. The growing band of non-zero
%      signal illustrates how a cell elongates over a typical growth cycle.
%
% ASSUMPTIONS
%   * A `cExperiment = babyExperiment` object already exists in the workspace
%     and its positions have been segmented/tracked (cellsToPlot populated).
%   * The two FRET channels exist in cTimelapse.channelNames.
%   * Single focal plane per channel (multi-z is mean-projected for safety).
%
% OUTPUTS (created in the workspace)
%   fretData  : struct collating the heat map and supporting data.
%   fretImage : the heat-map matrix (also stored in fretData.image).
%   A figure is drawn at the end to illustrate the result.

% ======================================================================= %
% ============================ PARAMETERS =============================== %
% ======================================================================= %
% Edit the values in this block, then run the whole script.

% --- The experiment object (must already be in the workspace) ----------- %
%   We only reference it by name here so the dependency is explicit.
assert(exist('cExperiment','var')==1 && isa(cExperiment,'babyExperiment'), ...
    'A babyExperiment object named "cExperiment" must exist in the workspace.');

% --- Positions to include ---------------------------------------------- %
%   Indices into cExperiment.dirs. Leave empty ([]) to use every position.
positions = [];

% --- FRET channels ------------------------------------------------------ %
%   Names must match cTimelapse.channelNames. The FIRST is the numerator and
%   the SECOND is the denominator of the ratio (numerator ./ denominator).
fretChannels = {'CFP', 'YFP'};

% --- Cell-length binning ------------------------------------------------ %
%   Width (in pixels of cell length) of each heat-map column/bin.
lengthBinWidth = 4;

% --- Weak-pixel masking ------------------------------------------------- %
%   After subtracting the local background, a pixel is only used in the ratio
%   if BOTH channels exceed (background + this margin). Raise it to be
%   stricter about which pixels count as real signal. In raw intensity units.
weakPixelMargin = 0;

% --- Background mask dilation ------------------------------------------- %
%   The union of all cell masks in a trench is dilated by this many pixels
%   before the surrounding pixels are taken as background, so that the faint
%   halo around cells is excluded from the background estimate.
backgroundDilate = 2;

% ======================================================================= %
% ========================== END PARAMETERS ============================= %
% ======================================================================= %


% Resolve the list of positions to process.
if isempty(positions)
    positions = 1:numel(cExperiment.dirs);
end

% Structuring element used to grow the cell-union mask for background.
se_bgd = strel('disk', backgroundDilate);

% Collected per-cell observations, accumulated across everything. Each entry
% is one (cell, time point) profile. We grow these with [] concatenation for
% simplicity; for very large experiments preallocate instead.
allProfiles = {};   % each cell: column vector of mean ratio along cell length
allLengths  = [];   % cell length (rows spanned by the mask) for each profile

pixelSize = NaN;    % microns/pixel, captured from the first cTimelapse

% ----------------------------------------------------------------------- %
% Loop over the requested positions.
% ----------------------------------------------------------------------- %
for posInd = positions(:)'
    % returnTimelapse loads (but does not attach) the cTimelapse for a
    % position. We never write back to it, as required by the brief.
    cTimelapse = cExperiment.returnTimelapse(posInd);

    if isnan(pixelSize), pixelSize = cTimelapse.pixelSize; end

    % Map the requested channel names to channel indices.
    numChannel = find(strcmp(cTimelapse.channelNames, fretChannels{1}), 1);
    denChannel = find(strcmp(cTimelapse.channelNames, fretChannels{2}), 1);
    assert(~isempty(numChannel) && ~isempty(denChannel), ...
        'Position %d: one of the FRET channels was not found.', posInd);

    % Tracked cells are flagged in cellsToPlot as [trap x cellLabel]. find
    % gives us the (trap, cellLabel) pairs we should extract.
    [trapList, cellList] = find(cTimelapse.cellsToPlot);

    % Time points that were actually processed for this position.
    timepoints = find(cTimelapse.timepointsProcessed);

    for tp = timepoints(:)'
        % --- Load and prepare the two channel images (full field) ------- %
        numImgFull = local_load_channel(cTimelapse, tp, numChannel);
        denImgFull = local_load_channel(cTimelapse, tp, denChannel);

        % --- Split the full images into per-trench (trap) images -------- %
        %   trapStack is [trapHeight x trapWidth x nTraps].
        numTraps = cTimelapse.returnTrapsFromImage(numImgFull, tp);
        denTraps = cTimelapse.returnTrapsFromImage(denImgFull, tp);

        trapInfo = cTimelapse.cTimepoint(tp).trapInfo;

        % --- Process each tracked cell at this time point --------------- %
        for c = 1:numel(trapList)
            trapNum   = trapList(c);
            cellLabel = cellList(c);

            % The cell may not be present (tracked) at this time point.
            cellInd = find(trapInfo(trapNum).cellLabel == cellLabel, 1);
            if isempty(cellInd), continue; end

            % Filled binary mask for this cell, in trench coordinates.
            cellMask = imfill(full(trapInfo(trapNum).cell(cellInd).segmented), 'holes');
            if ~any(cellMask(:)), continue; end

            % --- Local per-trench background for each channel ----------- %
            %   Union of every cell mask in this trench, dilated, then the
            %   surrounding pixels give a local background (median) per
            %   channel. Re-derived per cell for clarity; for speed you could
            %   compute it once per trench per time point.
            bgdMask = false(size(cellMask));
            for k = 1:numel(trapInfo(trapNum).cell)
                bgdMask = bgdMask | full(trapInfo(trapNum).cell(k).segmented);
            end
            bgdMask = ~imdilate(imfill(bgdMask, 'holes'), se_bgd);

            numTrap = double(numTraps(:,:,trapNum));
            denTrap = double(denTraps(:,:,trapNum));

            numBgd = median(numTrap(bgdMask));
            denBgd = median(denTrap(bgdMask));

            % --- Pixel-wise FRET ratio (background-subtracted) ---------- %
            numSub = numTrap - numBgd;
            denSub = denTrap - denBgd;

            % Mask weak pixels: require both channels above background by the
            % chosen margin so noisy near-background pixels are excluded.
            valid = (numSub > weakPixelMargin) & (denSub > weakPixelMargin);
            ratio = nan(size(numTrap));
            ratio(valid) = numSub(valid) ./ denSub(valid);

            % Keep only ratio values inside this cell's mask.
            ratio(~cellMask) = NaN;

            % --- Vertical profile along the cell length ----------------- %
            %   Mean across each row (cell width) of the in-mask ratio. Rows
            %   are dim 1; the cell is vertically oriented in the trench.
            rowsWithMask = find(any(cellMask, 2));
            rTop = min(rowsWithMask);
            rBot = max(rowsWithMask);
            profile = mean(ratio(rTop:rBot, :), 2, 'omitnan'); % column vector

            allProfiles{end+1} = profile(:); %#ok<SAGROW>
            allLengths(end+1)  = numel(profile); %#ok<SAGROW>
        end
    end
end

assert(~isempty(allLengths), ...
    'No cell profiles were collected - check positions, channels and tracking.');

% ----------------------------------------------------------------------- %
% Bin the profiles by cell length and build the centred, zero-padded heat
% map. Columns = length bins, rows = centred offset within the cell.
% ----------------------------------------------------------------------- %
maxLen = max(allLengths);

% Length bin edges/centres (in pixels of cell length).
binEdges   = 0:lengthBinWidth:(ceil(maxLen/lengthBinWidth)*lengthBinWidth);
binCentres = binEdges(1:end-1) + lengthBinWidth/2;
nBins      = numel(binCentres);

% Assign every profile to a length bin.
binIdx = discretize(allLengths, binEdges);

% The heat map has enough rows to hold the longest cell, centred.
nRows = maxLen;

% Accumulate sum and count so we can take the mean per (row, bin) cell while
% ignoring NaNs (weak/masked pixels) and the zero-pad regions.
imSum   = zeros(nRows, nBins);
imCount = zeros(nRows, nBins);
binCellCount = zeros(1, nBins);

for i = 1:numel(allProfiles)
    b = binIdx(i);
    if isnan(b), continue; end
    p = allProfiles{i};
    L = numel(p);

    % Centre this profile vertically within the nRows-tall column.
    top  = floor((nRows - L) / 2);
    rows = top + (1:L);

    % Only accumulate where the profile actually has a value.
    good = ~isnan(p);
    imSum(rows(good), b)   = imSum(rows(good), b)   + p(good);
    imCount(rows(good), b) = imCount(rows(good), b) + 1;
    binCellCount(b)        = binCellCount(b) + 1;
end

% Mean ratio per (row, bin); zero-pad (no data) shows as 0 in the image so the
% growing non-zero band illustrates elongation over the growth cycle.
heat = imSum ./ imCount;     % NaN where no data
heat(imCount == 0) = 0;      % zero padding for display

% Centred row-offset coordinate (in pixels) for the vertical axis.
rowOffsets = (1:nRows) - (nRows + 1) / 2;

% ----------------------------------------------------------------------- %
% Collate results into a single structure (and a convenience image var).
% ----------------------------------------------------------------------- %
fretData = struct();
fretData.image        = heat;          % nRows x nBins heat map
fretData.coverage     = imCount;       % how many cells contributed per pixel
fretData.binCentres   = binCentres;    % cell length (px) for each column
fretData.binEdges     = binEdges;
fretData.binCellCount = binCellCount;  % cells contributing to each bin
fretData.rowOffsets   = rowOffsets;    % centred offset (px) for each row
fretData.lengthBinWidth = lengthBinWidth;
fretData.pixelSize    = pixelSize;     % microns/pixel (for axis conversion)
fretData.channels     = fretChannels;  % {numerator, denominator}
fretData.positions    = positions;
fretData.nProfiles    = numel(allProfiles);

fretImage = fretData.image;

% ----------------------------------------------------------------------- %
% Illustrate by plotting the heat map.
% ----------------------------------------------------------------------- %
figure('Name', 'FRET ratio vs cell length');
imagesc(fretData.binCentres, fretData.rowOffsets, fretData.image);
axis xy;                 % put smaller offsets at the bottom
colormap(parula);
cb = colorbar;
cb.Label.String = sprintf('mean FRET ratio (%s / %s)', ...
    fretChannels{1}, fretChannels{2});
xlabel('cell length (pixels)');
ylabel('centred offset along cell (pixels)');
title(sprintf('FRET profile vs cell length (%d cell-time points)', ...
    fretData.nProfiles));


% ======================================================================= %
% Local helper: load one channel image for a time point, apply the standard
% image transformation and mean-project any z-stack to a single plane.
% ======================================================================= %
function img = local_load_channel(cTimelapse, tp, channelNum)
    img = cTimelapse.returnSingleTimepointRaw(tp, channelNum);
    img = cTimelapse.applyStandardImageTransformation(img, channelNum);
    img = double(img);
    if size(img, 3) > 1
        % Simplest safe handling of multi-plane channels; swap for max/sum/etc
        % if your assay needs a different projection.
        img = mean(img, 3);
    end
end
