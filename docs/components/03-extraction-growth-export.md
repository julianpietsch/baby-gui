# Extraction, compilation, growth rates and export

## 1. Purpose and files

Turns segmented and tracked cells into per-cell time-series (`extractedData`), merges positions (`cellInf`), derives lineage and growth rates, and exports images, CSV and HDF5.

| File (under `matlab/`) | Role |
|---|---|
| `@babyTimelapse/extractCellData.m` | dispatcher to `extractionParameters.extractFunction` |
| `@babyTimelapse/extractCellData{Standard,StandardParfor,StacksParfor,Dilated,MotherMachine,NucLocVariants}.m`, `extractCellPeaks.m`, `extractCellParamsOnly.m` | extraction variants |
| `@babyTimelapse/extractMotherDaughterArea.m` (+ `assignMothers.m`, `@babyExperiment/babyExtractLineage.m`) | lineage fields (read for context) |
| `@babyTimelapse/fastGRextraction.m` | growth rates straight from segmentation |
| `@babyTimelapse/exportStacks.m`, `makeSegmentationMovie.m` | image export |
| `@babyExperiment/{setExtractParameters,guiSetExtractParameters,extractCellInformation}.m` | parameters and driver |
| `@babyExperiment/compileCellInformation{,ParamsOnly}.m`, `compileMetaData.m`, `compileChambers.m`, `exportDataToCSV.m` | compile/export |
| `grsFromCellInf.m`, `@grData/grData.m` | growth rates, result container, HDF5 |
| `exportCurated.m`, `save_tiled.m` | training-data export |
| `Nursery.m`, `palette.m`, `+BABYutil/{GetSubStack,PutSubStack,get_cell_image}.m` | utilities |
| `external/{splinefit,SLMtools,progress}` | third party |

Conventions: Matlab 1-based; arrays `(row, col)`. `cellCenter = [x(col), y(row)]`, 1-based, **in trap-image coordinates** (`babySegment.m` flips the server's centres; `extractCellDataMotherMachine.m:596` indexes rows with `cellCenter(2)`). Docstrings saying "relative to trap centre" are wrong. `trapNum`, `cellNum`, `posNum` and time-point indices are 1-based. Time-series are `(cells, timepoints)`.

## 2. Reachability (verified by grep)

| Item | Reached from |
|---|---|
| `extractCellInformation`, `compileCellInformation`, `compileChambers`, `exportDataToCSV`, `exportCurated`, `fastGRextraction`, `makeSegmentationMovie` | **No GUI callback.** Command line/script only. `experiment_processing.m` calls extract, lineage and compileChambers (l.50-58) |
| `exportStacks` | **GUI**: `babyGUI` "Save stack..." (`@babyGUI/InitialiseControls.m:227-236,945-948`) |
| `extractCellDataStandardParfor` | default (`babyTimelapse.defaultExtractParameters`: `type='max', channels='all', nuclearMarkerChannel=NaN, maxPixOverlap=5, maxAllowedOverlap=25`) |
| `extractCellDataStandard`, `extractCellParamsOnly` | only via `guiSetExtractParameters` (Standard only if already set by hand; ParamsOnly via its "basic" choice) |
| `extractCellDataMotherMachine` | `experiment_processing.m:26` |
| `StacksParfor`, `Dilated`, `NucLocVariants`, `extractCellPeaks` | no references; only if a user sets the function handle manually |
| `compileCellInformationParamsOnly` | unreferenced; superseded (own header) |

Whether users invoke the unreferenced ones from the console cannot be known from the repo (open question Q1).

## 3. Parameters and dispatch

`extractionParameters = {extractFunction: handle, functionParameters: struct}`, stored per timelapse.

`extractCellData(cTimelapse, cStats)` (`extractCellData.m`): if `cStats` isa `experimentSampleStats` (class **not in repo**) it is put in `functionParameters.cStats` for the run; calls the function; stores a copy as `extractedData(1).extractionParameters`.

`extractCellInformation(cExp, positions=find(posTracked), doParameterGUI=true, params, cStats)`: optionally show the dialog, `setExtractParameters`, then per position `extractCellData` and save. Log parsing is commented out (l.69).

`setExtractParameters(cExp, positions=all, params=default)`. `nargin<3` gives the default.

`guiSetExtractParameters` dialogs, only when the function is Standard, StandardParfor or ParamsOnly (others returned unchanged):
1. single-select list "What to extract?": `max, mean, std, sum, basic`. `basic` sets ParamsOnly and `functionParameters=[]`. Another choice on a ParamsOnly setup switches to StandardParfor.
2. multi-select channel list; `channels` = **numeric indices**.
3. Standard only: `settingsdlg` (not in repo) for nuclear channel (`not applicable` gives NaN), candidate pixels (25), final pixels (5).

Cancelling a list errors (`list{[]}`).

| Parameter | Variants | Meaning / default |
|---|---|---|
| `channels` | all | Standard, Parfor, Dilated: indices or `'all'`. StacksParfor, Peaks, MM, NucLoc: **cell array of names** (asserted) |
| `type` | all | z-projection `max,min,mean,std,sum`; later variants accept per-channel cell |
| `stacks` | 4 later | cell of z indices per channel; `[]` = all |
| `ffcorr`, `maskonly`, `cStats` | 4 later | flat field; `ffcorr` defaults true iff `cStats` given |
| `pixelSize` | 4 later | read into `px_size`; used only by MM (and the NucLoc z/x scalar test) |
| `nuclearMarkerChannel`, `maxPixOverlap` (5), `maxAllowedOverlap` (25) | Standard | `maxAllowedOverlap=max(it, maxPixOverlap)` |
| `timepoints` | Dilated | subset (indexing logic `timepoints(processed(timepoints))`) |
| `nerode` (2), `ndilate` (2), `experiment_background`, `xyshift_model`, `xyshift_coefs` | MM | |
| `gaussianLocParams`, `gaussianLocDWParams` | NucLoc | mp: optBgdQ .24, alpha .85, nucFrac .34, nucArea 4.3; dw: .24, .85, .28, 4.0 |

## 4. Common pipeline

1. Selected cells: `[trap,cell]=find(cellsToPlot)` (sparse, rows = traps, cols = cell labels), sorted by trap then label. This is the row order.
2. Columns: time points; only `find(timepointsProcessed)` are filled.
3. Image: Standard/Parfor/Dilated use `returnSingleTimepoint(tp,ch,'stack')` (corrected, double), then project. Later variants load raw stacks (asynchronously with a `timer`), apply flat field, then `applyStandardImageTransformation`, select `stacks`, project.
4. Trap crop: `returnTrapsFromImage`: size `(2*bb_height+1, 2*bb_width+1)` centred on `round(trapLocations)`, padded with image mean.
5. `segmented` is a sparse logical **outline**; cell mask = `imfill(outline,'holes')`; used only if `cellCenter` non-empty.
6. A channel whose whole image is zero is skipped. Arrays are sparse double, so **0 means absent or true zero**.

### 4.1 Image corrections (`applyStandardImageTransformation.m`, in order)
1. If `BackgroundCorrection{ch}`: `img = off + (img-off).*corr` (`off=BackgroundOffset{ch}`), else `img.*corr`.
2. Rescale to `scaledImSize` if different from `rawImSize` (bug: resizes the whole `img` for every slice).
3. `flipud` if `image_flipud`.
4. Rotate by `image_rotation` degrees, bilinear, mean-padded, cropped.
5. Channel registration `offset(ch,:)=[x y]`: pad by `abs` with image mean and crop (positive shifts left/up).

`setBackgroundCorrection` (cell per channel) and `setChannelOffset` (n-by-2) set these per position.

Extra in the four later variants: `flat=(raw-darkfield)./flatfield` (or `maskonly`: NaN outside `apermask`), applied to the raw stack before step 1. `flipFFimg`: if `segmentationSource=='Folder'` then `rot90` then `flipud`; if `flipchannels(ch)` then `flipud` (bug: tests `length>ch`, should be `>=`).

## 5. Variants and output fields

Shape is `(ncells, ntps)` unless stated. `ntps = numel(timepointsProcessed)` except StacksParfor (`find(processed,1,'last')`). Units are camera intensity (or flat-field ratio) and pixels. No variant converts to um.

Notation: `P` = mask pixels of projected trap image; `n=|P|`; `k=ceil(0.025 n)`; `M` = outline pixels; `topk` = mean of k largest.

### 5.1 `trapNum`, `cellNum`
Row vectors `(1,ncells)` in every channel element (Peaks: element 1 only; ParamsOnly: **column** vectors).

### 5.2 Standard / StandardParfor / Dilated (channel index = element index of `extractedData`)

Shape fields (`area, radius, eccentricity, segmentedRadius, xloc, yloc`) are filled **only in element 1**; other elements hold zeros.

| Field | Definition | Std | Parfor | Dil |
|---|---|---|---|---|
| area | n | y | y | y |
| radius | stored `cellRadius` = mean of spline knot radii | y | y | y |
| segmentedRadius | `sqrt(n/pi)` | y | y | y |
| eccentricity | `regionprops` | - | y | y |
| xloc, yloc | `cellCenter(1)`, `(2)` | y | y | y |
| mean, median | of P | y | y | y |
| std, min | of P (std uses N-1) | y | y | y |
| max5 | **differs**: Std mean of top `min(maxPixOverlap,n)`; Parfor `topk` (2.5%); Dil top `min(5,n)` | y | y | y |
| max25p | `topk` (name means 2.5%) | - | - | y |
| membraneMedian | median M | y | y | **other meaning** (below) |
| membraneMax5 | Std top `min(maxPixOverlap,n)` of M; Parfor top k of M | y | y | **other** |
| proteinLocalization | `max5/median` | - | y | - |
| nuclearTagLoc | see note A | y | zeros | - |
| smallmean, smallmedian | of `imerode(mask, disk2)` | y | y | - |
| smallmax5 | see note B | y | y | - |
| imBackground | median of trap pixels outside all cells (NaNs removed; whole trap if none) | y | y (**bug D1**) | y (**bug D1**) |
| imBackgroundDistant | median outside `imdilate(allcells, disk3)`; NaN if none | y | - | - |
| cellHaloMedian/Mean/Q95 | stats of `imdilate(mask,disk3) & ~mask` (Q95 = `quantile(.,0.95)`) | y | - | - |
| imBackgroundOuter | median outside `imdilate(allcells, disk2)` | - | - | y |
| outerArea/Mean/Median/Max5 | over `O=imdilate(mask,disk2)` (max5 = top 5) | - | - | y |
| membraneArea/Mean/Median/Max5 | over ring `O & ~mask` | - | - | y |
| radiusFL, nucArea, distToNuc | copied from `cell.cellRadiusFL/nucArea/distToNuc` (legacy; never written by current code); NaN if empty | y | y | - |

Note A (Standard): `N` = max z-projection of the nuclear channel; candidates = `maxAllowedOverlap` brightest-in-N pixels of P; `nuclearTagLoc = mean(top min(maxPixOverlap,n) channel values among candidates)/median(P)`.

Note B: kernel = 3x3 plus sign (five ones). Standard: `conv2(trap,K)` **full** (not `same`), then indexed by the trap-sized mask, so it samples wrong pixels (bug). Parfor and later: `K=imresize(K, (0.025 n)/5)` (bicubic, not normalised), `conv2(...,'same')`, max inside mask.

### 5.3 StacksParfor, Peaks, MotherMachine, NucLocVariants (channel name = element order)

`extractedData(chi)` follows `parameters.channels`.

| Field | Definition | Stacks | Peaks | NucLoc | MM |
|---|---|---|---|---|---|
| imQuantiles `(41,ntps)` dense | `quantile(imgaussfilt(projFullImage,2), 0:0.025:1)` | y | y | y | y |
| radius, area, xloc, yloc (element 1 only) | as above | y | y | y (**xloc/yloc bug D5**) | y |
| mean, median | of P | y | y | y | y |
| max5px | top `min(5,n)` | y | y | y | - |
| max2p5pc | `topk` | y | y | y | - |
| imBackground | median outside all cells of the trap | y (correct) | y | y | y, outside mask dilated by `ndilate` |
| smallPeakConv | note B (Parfor form) | y | y | y | - |
| nucEstConv | note C | y | y | y | - |
| nucEstConv3 | 3-D analogue | zeros (code commented out) | broken D4 | broken | - |
| xtrap, ytrap (el. 1) | `trapLocations.xcenter/ycenter` (full-image px) | y | y | - | - |
| xpos, ypos (el. 1) | `trapcentre - bb - 1 + cellCenter` (full-image px) | - | - | y | - |
| nPeaks, meanPeakIntensity, minPeakIntensity | note D | - | y | - | - |

Note C (`nucEstConv`):
```
a=0.95; r=sqrt(0.085*n/pi); sd=r/sqrt(chi2inv(a,2)); hw=ceil(2r)
G=fspecial('gaussian',(2hw+1)^2,sd)          % sums to 1
I=trap-median(P); I(~mask)=0
nucEstConv = max(conv2(I,G,'same'))/sum(G(:).^2) * a / (pi*sd^2*chi2inv(a,2))
```
Units: intensity (above cell median) per pixel area, i.e. an integrated-signal estimate divided by nuclear area.

Note D (Peaks): radius 3.5, `sd=3.5/sqrt(chi2inv(.95,2))`, `hw=7`; per z slice convolve with LoG (`fspecial('log')`) and Gaussian; take **min over z** of LoG, **max over z** of Gaussian. Peaks = connected regions of `LoG < -35` (hard coded), one per region at its minimum. A cell owns peaks inside `imdilate(mask,disk1)`; `nPeaks` = count, mean/min of the Gaussian image at them (0 if none).

#### MotherMachine extras
Parameters: `nerode`, `ndilate` disks. Traps are trenches.

| Field | Shape | Definition |
|---|---|---|
| innerMean, innerMedian | cells | over `imerode(mask,disk(nerode))` |
| meanBlur, innerMeanBlur | cells | same on `imgaussfilt(img,1)` |
| meanLog | cells | `mean(log(P))` |
| meanLogBgdSub, meanLogBlurBgdSub | cells | `mean(log(v-bgd))` over `v>bgd`; `bgd`=nanmedian of image with all trap boxes NaNed |
| meanLogBlurExptBgd | cells, optional | same with `experiment_background(chi)` |
| meanShift, meanLogShiftBgdSub, meanBlurShift, meanLogBlurShiftBgdSub, meanLogBlurShiftExptBgd | cells, optional (needs both `xyshift_*`) | patch translated by `x2fx([row col],model)*coefs{chi,1..2}` via `imtranslate`, then as above |
| bgdvert | cells | row-wise median of non-(dilated-cell) trap pixels, `medfilt1(...,11,'omitnan','truncate')`, at row `round(y)` |
| bgdleft, bgdright | cells | per image row, minimum of row-wise median-filtered image (width `2*round(spacing/6)+1`) between neighbouring trench centres (`polyfit(y,x,1)` trench slope), median filtered vertically; averaged over cell rows +/- `round(spacing/2)` |
| pillmean, pillmedian | cells | pill-shaped mask on the cell's major axis; half-width `2*0.16/px_size` px (largest region only) |
| trapX, trapY, trapNCells (el. 1) | `(ntraps,ntps)` | trap position and label count |
| trapBgdMean/Median/Area | `(ntraps,ntps)` all elements | stats over `trapImage(cellLocAllCellsBkg)`, which is the **union of cell masks over all traps**, not background (D2) |
| nonTrapBackground | `(1,ntps)` | the `bgd` above |

#### NucLocVariants
Also preallocates `nucEstConvDW, gaussianLoc{,Unscaled,DW,DWUnscaled,Bgd,BgdQDev,DWBgd,DWBgdQDev}, ksOptBgd{,DW,Quantile,QuantileDW}, alphaRadius{,DW,Area,AreaDW}`. **The function cannot run**: `nFl`, `proj_fl_img`, `cmask`, `mX`, `mY`, `fl_img`, `ztypes`, `cImgDW` are used undefined (`extractCellDataNucLocVariants.m:526-590`). The gaussian fields are only ever set to NaN. The rest can be reconstructed: see the migration plan §6.

### 5.4 ParamsOnly (no image access)
One element. `radius, xloc, yloc` (and `nucArea, distToNuc, radiusAC` if present). `mean, median, max5, std, small*, min, imBackground` exist but stay zero. Width `numel(timepointsToProcess)`. Side effect: may rewrite `timepointsProcessed` (l.19-25). Loop indexes processed flags by position in `timepointsToProcess` (wrong if that is not `1..N`).

### 5.5 Duplication summary
- Parfor, Dilated, StacksParfor are copy-forks of Standard; Peaks and NucLoc fork StacksParfor; MM forks Peaks-style loading.
- Name clashes: `max5` has three definitions; `max5px` equals Dilated `max5`; `max2p5pc` equals Parfor `max5` and Dilated `max25p`; `membrane*` means outline pixels (Std/Parfor) or a 2 px dilation ring (Dilated).
- Practical port set (inference): one engine with a measure registry covering Parfor (default), ParamsOnly and MM; Stacks/Peaks measures as options.

## 6. Lineage, births, Nursery

`cellMothers(trap,label) = mother label` (0 none), sparse.

`assignMothers(traps, mintps=3)`: needs `baProbs(mother,daughter)` per time point. Drops labels seen in fewer than `mintps` points; over time accumulates `cumIsMother=max(sum(baProbs,2))`, `cumIsDaughter=max(max(baProbs))`, `cumAssign += baProbs.*(1-cumIsMother(candidate daughter))`; `softmax` over mothers (columns); daughters are `cumIsDaughter>0.5`.

`babyExtractLineage(cExp, poses=all, assign=true, mintps, calcEllipse)`: optionally `assignMothers`, then `extractMotherDaughterArea`, save. Adds to `extractedData(1)` (width = last processed tp):

| Field | dtype | Definition |
|---|---|---|
| area | int16, -1 absent | filled mask pixels. **Overwrites** the extraction `area` |
| daughterArea | int16, -1 absent | current daughter; carried forward if it temporarily disappears |
| daughterLabel | uint16, 0 none | current daughter: each unconsumed daughter of this mother present at tp (lowest label first) becomes current |
| births | sparse logical | true where a new daughter is adopted |
| mothers | sparse column | `cellMothers(trap,cell)` |
| ellipseMajor/Minor, daughterEllipse* | sparse double | `regionprops` if `calcEllipse`, else `trapInfo.ellipseDims`; written only if any non-zero |
| volume, daughterVolume | sparse double | BABY `cellVolumes` (px^3) |

Bug: with stored `ellipseDims`, `dEllipseMajor` is assigned twice and `dEllipseMinor` never (`extractMotherDaughterArea.m:114-115`). Running extraction after lineage discards these fields (extraction replaces `extractedData`).

`Nursery.m` is **not** lineage: it is a preferences singleton (username, Omero/Couch credentials, local Omero cache table) saved via `BABYutil.AutoSaving`. Only user: `OmeroDataset.m:322`. References missing `CouchServer`, `passcode`, `MetaInfo`, undeclared `slib_cache/mlib_cache`. Do not port.

## 7. Compilation and `cellInf` layout

`compileCellInformation(cExp, positions=find(posTracked), force=false)`:
- Starts from the first position's `extractedData`; appends rows from later positions (preallocating 50,000 rows).
- `trapNum, cellNum, posNum, mothers` live in element 1; others get `[]` for trapNum/cellNum.
- A position is skipped if its `extractionParameters` differ (`isequaln`) unless `force` (which then blanks the stored parameters), or if it has no cells.
- **Time points are intersected with the first position's `timepointsProcessed`** (l.139-142).
- Padding: sparse 0; int16 -1; uint8/uint16 0. A non-empty dense double per-cell field raises "unrecognised cellInf type".
- `imQuantiles` becomes `(41, ntps, npos)`; `nonTrapBackground` `(npos, ntps)`.
- Trap-wise fields (only if every position has `trapNCells`): vertically stacked `(sum ntraps, ntps)` with `trapWiseTrapNum`, `trapWisePosNum` column vectors.
- Then `compileMetaData` and `saveExperiment`; Omero archive tagging (`addArchiveTag`, `writeOmeroLog` missing).

`compileMetaData` (parses log file if `posTimes` empty; returns silently if still empty) adds to element 1: `extractedTimepoints (ncells,ntps)` logical, `date`, `times (ncells,ntps)` **minutes**, `timepointsNotProcessed` sparse logical, `annotations` = experiment metadata struct.

`compileCellInformationParamsOnly` appends only radius, trapNum, cellNum, xloc, yloc, posNum, (nucArea, distToNuc). Do not port.

`compileChambers(cExp, 'cellfilt', fn(cellInf), 'extract','all', 'full_daughters',true, ...grData args)`: for each `chamberMap` field: compile those positions, build `grData(cellInf, ..., 'pixel_size', cExp.pixelSize)`, save `saveFolder/chamberResults_<name>.h5`; restores `cellInf`. With `'all'`, fields empty/all-zero in elements 2..end are "general"; the rest are extracted as `<channel>.<field>`. Channel names come from `functionParameters.channels`, so this **only works with name-based variants**; numeric indices (Standard/Parfor from the dialog) break `strcat`/`regexprep` (inferred from code).

## 8. Growth rates (`grsFromCellInf.m`)

`[M,D] = grsFromCellInf(cellInf, ...)`. Needs `times` (minutes), `births`, `daughterLabel`, `trapNum, cellNum`, volume/area fields, so requires lineage + compile (or fastGR). Accepts `cellResults` (class missing).

| Option | Default | Option | Default |
|---|---|---|---|
| cellfilt | all cells | timepoints | all |
| vol_type | `conical-corrected` | gr_method | `slmfixed` |
| log_gr | false | full_daughters | false (grData callers: true) |
| pixel_size | 0.263 um | extract | {} (`name` or `channel.name`) |
| mW, dW | [] | usefilters | true |
| smallVolThresh / smallGrowthThresh | 7 um^3 / 10 um^3 h^-1 | joinVolThresh | 7 um^3 |
| shortTPthresh | 5 tps | birthHandling | `none` |

`times` are converted to hours (/60).

### 8.1 Volume (um^3, pixel size `s`)
| vol_type | formula |
|---|---|
| conical | `volume*s^3` (0 = NaN) |
| conical-corrected | `(volume+area)*s^3` |
| fromarea | `4/3*pi*sqrt(area/pi)^3*s^3` |
| ellipsoid | `pi/6*maj*min^2*s^3` |
| length | `maj*s` (um) |
| area | `area*s^2` (um^2) |
| rod | `(pi*(min/2)^2*(maj-min)+4/3*pi*(min/2)^3)*s^3` |

`full_daughters=false` uses the `daughter*` fields instead of the daughters' own rows.

### 8.2 Extracted fields
Name is `field` or `<channelkey>_field` (non-alphanumerics stripped). Vectors are indexed by cell or time. Sparse non-logical values: 0 becomes NaN. Integers become double. `births`, `daughterLabel` only go to `D`.

### 8.3 Daughter filtering (only `full_daughters && usefilters`, l.422-515)
1. Drop tracks with no data.
2. Drop if `max(V) < smallVolThresh` and `g < smallGrowthThresh`, `g = sign(i_max-i_min)*(max-min)/(t_end-t_start)`.
3. Join pairs where one ends at `tp-1` of the other's start and `min(|V_prev_end+g_prev*dt - V_next_start|, |V_next_start-g_next*dt - V_prev_end|) < joinVolThresh`; greedy smallest first; data copied into the later track. In a chain of 3+ the earliest segment can be lost (track start/end not updated; inferred).
4. Drop tracks with `< shortTPthresh` points.
5. Rebuild mother `births` (daughter start tps) and `daughterLabel` (start to `min(own end, next start)`).

### 8.4 Smoothing
Mother options `fP=3, fW=11, sW=7`; daughter `fP=4, fW=11, sW=5, increasing='on'`. `mW/dW` set `fW=sW=w` (and `fP=w-1` if `w<=fP`). Outputs `svol, grs, d2v` (smoothed, 1st, 2nd derivative per hour).

- `slmfixed` (default) / `slmfree`: `slmengine` least-squares cubic spline (toolbox default degree 3, regularization 1e-4), `knots=max(round(span/sW),2)`, equally spaced or free interior knots, natural end conditions, monotone increasing for daughters. NaN gaps are excluded from fit, evaluated over `first..last`.
- `sgolay`: interior NaNs linearly interpolated; if span>=fW, `savitzkyGolayFilt(V,fP,d,fW)` with `gr=out1/(-dt)`, `d2v=out2/dt^2`; else linear fit. **`savitzkyGolayFilt` is not in the repo** (l.598), so this needs an external file.
- Fewer than 2 points: NaN.

### 8.5 birthHandling
- `none`: fit whole mother series.
- `split`: fit independently between births.
- `cumulative`: replace the difference across each birth by `V_m(btp)+V_d(btp)-V_m(btp-1)` (log: `log(exp(Vm(btp))+Vd)-Vm(btp-1)`), cumulative sum (`omitnan`, so gaps become flat), then fit.

With `log_gr`, `svol` is log volume and `grs` is specific (h^-1).

### 8.6 Outputs
`M` (`ncells x ntps`): `times, vol, births, daughterLabel(NaN none), svol, grs, d2v`, vectors `posNum, trapNum, cellNum, mothers` (if present), extracted fields. `D{m}`: struct array per daughter with `times, vol, svol, grs, d2v`, extracted fields (`tps` when not full_daughters).

### 8.7 `grData`
Constructor args as above plus `save_D=true, log_gr=false, shortTPthresh=5, extract`. `meta` = non-numeric cellInf(1) fields (function handle to string).
- `flatten_dVols(nmin=shortTPthresh)`, `flatten_dGRs`: `(ncells,ntps)` NaN matrix merging daughters with `>=nmin` points (later overwrite). For log_gr, dGR = `exp(svol).*grs`. Errors if no mother has daughters.
- `Ml`: for each cell, rows replaced by concatenated ancestor history (needs `mothers`); adds `sisterLabel`. `mother_inds`: row index of each cell's mother (uint16, fewer than 65535 cells).
- `saveData(deflate=4)` deletes and rewrites: `/args`, `/meta` = JSON text as **uint16 code arrays**; `/M/<field>` (logical to uint8); `/D/<m>/<field>` (m = 1-based mother row, daughters x time; skipped if `save_D=false`). Matlab column-major: in h5py the shapes are **reversed**, `M/vol` is `(ntps, ncells)` and `D/<m>/vol` `(ntps, ndaughters)`; vectors gain a length-1 axis.
- `grData.loadFrom(file)` reads attrs or datasets `args/meta`; uint8 with max<=1 becomes logical.

### 8.8 `fastGRextraction(tps=processed, 'selTimepoints', 'fraction'=0.8, 'daughter_fraction'=0.8, 'volEst'='baby', 'gr_method'='sgolay', 'pixel_size'=0.182, ...passed to grData)`
- Mothers: labels listed in `cellMothers` present in `>= fraction` of selTimepoints, plus all descendants.
- Volumes: `cellVolumes` (baby), `pi/6*prod(ellipseDims([1 2 2]))`, or sphere from mask area (all px^3, then `vol_type='conical'`). Empty `pixel_size` uses timelapse's.
- Births: daughters ordered by (first tp, duration ascending); a daughter's birth must be after the previous one; it stays current until the next.
- Times: `(0:ntp-1)*metadata.acq.times.interval/60` (interval presumably seconds).
- Filters: `any(births) & frac(non-NaN vol)>=fraction`; after fitting `any(births) & nDaughterTps/nMotherTps >= daughter_fraction`.
- Returns `trapNum, cellNum, posNum(=1), times, vol, births, daughterLabel, svol, grs, d2v, daughterVolume, daughterGR` (dense, NaN). The docstring's `volume/GR/logGR` names are wrong.
- Default `sgolay` depends on the missing function.

### 8.9 Python equivalence (`baby/python/baby/postprocessing.py`, `volume.py`)
| Topic | Matlab | Python |
|---|---|---|
| GR method | SLM spline or Savitzky-Golay | Matern GP (`gaussianprocessderivatives`, optional extra in `pyproject.toml`; `MissingDependency` if absent). **Not equivalent** |
| Input | cellInf / extractedData | a `grData` `.h5`: `M/{times,vol,posNum,trapNum,cellNum,mothers,daughterLabel,births}`, `D/*/{times,vol}`, `(ntps,ncells)` |
| Outputs | `svol, grs, d2v` | same names plus `*_std`, written back into the file |
| Birth handling | none/split/cumulative | none or split (`-s`, with flicker masking); no cumulative |
| Daughter filtering/joining, vol_types, lineage | yes | no (`-l` log option only) |
| Volume | BABY conical; "corrected" adds area | `volume.conical = 4*sum(EDT inside)+filled area` |

Also present only in Python: cytokinesis detection from GR crossing. `main()` uses `sys` without importing it.

## 9. CSV export (`exportDataToCSV.m`)
`exportDataToCSV(cExp, folder, name_root, detail_struct)`; each `detail_struct(i) = {channel (element index), field, name_tail}`. Writes `folder/[name_root name_tail]` = `dlmwrite(full(cellInf(channel).(field)), ',', precision 16)`. **No header, no ID columns**: rows are cells (order of trapNum/cellNum/posNum), columns time points, absent = 0. No GUI.

## 10. Image export

### 10.1 `save_tiled(stack(h,w,n), filename, desc, layout='row')`
Adds `tilesize=[h,w]`, `ntiles=n`, `layout=[1,n]` (`column`: `[n,1]`), concatenates, writes PNG with text key `Description` = `savejson('',desc,'Compact',1)` (**JSONLab**, external). The explicit `[r,c]` layout path fills column-major, unlike Python's row-major reader (unused).

### 10.2 `exportCurated(cExp, 'Folder', 'Marks', 'Channel'='brightfield', 'poses', 'traps', 'timepoints', 'exportFocusStacks'=false, 'weight', 'pixel_size')`
- Marks default `isCurated` (`all` for samples class). `marks.<name>{pos}` = uint16 `[trap, timepoint]` pairs, set by `babyGUI.setMark` (`babyGUI.m:855-895`). Also `'all'`, `'triplets'` (equal-length pos/trap/tp).
- Folder dialog if not given. Channel names matched case-insensitively and re-capitalised as in the experiment; `Channel` may be a list (concatenated in z) or empty (outlines only).
- Images go through `returnSingleTimepoint(...,'stack')` (all corrections of 4.1), cropped per trap, cast to the **raw dtype** (usually uint16, rounded/saturated). A check errors if preprocessing changes size or intensity quantiles.

Filenames (flat folder; Python-style zero padding):
```
pos%03u_trap%03u_tp%04u_<channel1[_channel2...]>.png     e.g. pos001_trap002_tp0003_Brightfield.png
pos%03u_trap%03u_tp%04u_segoutlines.png
```
(samples class: subfolder per experiment dir, IDs from `ds_*`.)

PNG content:
- channel image: `(h, w*nz)`, z slices left to right.
- segoutlines: 1-bit, `(h, w*ncells)`, one **unfilled outline** per tile in `trapInfo.cell` order; empty trap: one blank tile.

Description JSON keys:

| Key | channel | segoutlines | Value |
|---|---|---|---|
| experimentID | y | y | `cExp.id` (string; derived from the acq-file path) |
| position, trap, tp | y | y | 1-based integers (tp = `cTimepoint` index) |
| pixel_size | if given | if given | um/px; **omitted by default** |
| channel | joined names | `"segoutlines"` | |
| weight | - | if given | |
| cellLabels | - | y | labels aligned with tiles; `[]` if empty |
| focusStack | - | if requested | per-cell focus values (errors if missing) |
| buds | - | y | aligned with cellLabels: current bud label for mothers else 0 |
| tilesize, ntiles, layout | y | y | `[h,w]`, n, `[1,n]` |

Bud logic: per trap, per mother, over processed tps, the newest unconsumed daughter present becomes current; `buds` set only if that daughter is present in this frame.

**JSONLab quirk** (inferred): one-element arrays are written as scalars. The Python side already copes (`io.aslist`, `preprocessing.py` and `segmentation_trainer.py` convert ints); `preprocessing.py:445` `enumerate(info.get('buds'))` would fail on a scalar.

### 10.3 Check against `baby.io`
- `load_tiled_image` reads `tilesize, ntiles, layout`: row layout compatible; returns `(h,w,n)`.
- `load_paired_images(typeA='Brightfield', typeB='segoutlines')` uses a case-sensitive `^(.*)_(Brightfield|segoutlines)\.png$` and raises if unpaired; with a lower-case channel name pass `typeA`.
- `TrainValTestPairs.add_from` uses suffixes `brightfield`/`segoutlines` case-insensitively; multi-channel names only match if they end in the suffix. Grouping uses `experimentID, position, trap`.
- Metadata loader needs `experimentID, position, trap, tp, cellLabels`; tracker training also reads `pixel_size` (`tracker/training.py:158`).
- `save_tiled_image` defaults to a near-square grid; Python export should pass `layout=(1,None)` to match.

### 10.4 `exportStacks(exportdir, channel=1, timepoints=all, traps=all)` (GUI)
GUI passes the chosen channel, current tp and current trap to the chosen folder. File `<posname>_trap%03u_tp%04u_<channel>.png`, uint16 row-tiled z stack, JSON `experimentID(metadata.exptid), position(posname string), trap, tp, channel, pixel_size, tilesize, ntiles, layout`. Requires `exptid` and `posname` (set in `returnTimelapse.m:38-39`). Naming differs from `exportCurated`.

### 10.5 `makeSegmentationMovie(channel=1, folder, name, if_tracked=true, tps, traps)`
Would write tiled-trap PNGs `<name>ch%2.2d_tp%6.6d.png` with per-label random HSV outlines (seed 1). **Broken**: `returnTrapsSegResTimepoint`, `MakeMegaImage`, `SwainImageTransforms` are not in the repo; `if_tracked` unused. Unreachable.

## 11. Utilities and external code

| Item | Users | Notes |
|---|---|---|
| `GetSubStack(stack, centres[row col z], size, pad=mean)` | `identifyTrapLocationsSingleTP.m:162`, `get_cell_image` | crop with padding; `centre-ceil(size/2)+(1:size)`; numpy slicing |
| `PutSubStack` | `cTrapSelectDisplay.m:133`, `identifyTrapLocationsSingleTP.m:100` | inverse, clipped |
| `get_cell_image(img, size, centres[x y], m)` | none | dead code |
| `palette(name or index or cell)` | **none in repo** | named RGB table /255; default cycle = Paul Tol bright: #4477AA, #EE6677, #CCBB44, #66CCEE, #AA3377, #228833, #BBBBBB |
| `external/splinefit` (J. Lundgren 2010, BSD 2-clause) | `+BABYutil` radial-spline outline functions (periodic splines; not my scope) | replace with scipy periodic splines; verify numerically |
| `external/SLMtools` (J. D'Errico 2017, BSD 2-clause) | only `grsFromCellInf` | `scipy.interpolate` / custom constrained LSQ |
| `external/progress` (R. Stapenhurst 2010, BSD 2-clause) | `Progress` dialog: `babyGUI.m`, `ImageCache.m`, `babyLogging`, `compileMetaData`, `parseLogFile` | Qt progress dialog |

No `addpath` exists in the repo; users put these on the Matlab path themselves.

## 12. Interactions
`babySegment` fills `trapInfo` (cell outlines, `cellVolumes`, `ellipseDims`, `baProbs`, `cellMothers`) -> tracking/curation GUI edits -> `cellsToPlot` (selection) -> `extractCellInformation` -> `babyExtractLineage` -> `compileCellInformation` -> `compileChambers`/`grData` -> `.h5` -> Python `postprocessing`. In parallel: marks in GUI -> `exportCurated` -> BABY training.

## 13. Defects, dead code, Matlab-only

| ID | Defect |
|---|---|
| D1 | StandardParfor (l.202-210) and Dilated (l.156-166): background mask loop indexes traps with `allIndex` not `allTrapIndex`, so **every cell's imBackground uses the cell mask of the last trap**. Default method affected |
| D2 | MM `trapBgd*` are computed over cell pixels (l.348, 485) |
| D3 | Standard `smallmax5` uses full convolution (misaligned) |
| D4 | Peaks `nucEstConv3`: `conv3` undefined, 3-D `fspecial('gaussian')`, full-image stack masked by trap mask (l.467-482). Errors for multi-z data with spacing metadata |
| D5 | NucLoc: undefined variables; `xyloc=cellCenter(1)` then `xyloc(2)` |
| D6 | `exportCurated` l.334: `l(ti)` is indexed by position within that time point's traps, but built per all traps: **wrong `buds` in training data** whenever a tp has only a subset of marked traps |
| D7 | `exportCurated` non-Omero path treats marked tp as an index into processed tps (`tpInds(tp)`); wrong if processed tps are not `1..N`. Omero path treats it as actual tp |
| D8 | `exportCurated` Omero path broken (`cat` result discarded, cell array then indexed 4-D, l.277-282) |
| D9 | `dLabels` absent from all frames gives index 0 error (`cellLabelMap`) in exportCurated and extractMotherDaughterArea |
| D10 | Intensity-scale check uses signed `sum` of quantile differences |

Dead or missing: `experimentSampleStats`, `cellResults`, `babyExperimentSamples`, `savitzkyGolayFilt`, `conv3`, `settingsdlg`, `SwainImageTransforms`, `returnTrapsSegResTimepoint`, `addArchiveTag`, `writeOmeroLog`, `CouchServer`, `passcode` are not in the repo. Need: JSONLab, Image Processing and Statistics toolboxes.

Matlab-only, do not port: `timer` image prefetch, `parfor`, sparse-as-missing, `find` row/column workarounds, chunked preallocation, function handles in saved data, Omero branches.

## 14. Open questions
- Q1: which of Standard, StacksParfor, Dilated, Peaks, MM are used in practice? "Keep all functionality" depends on this.
- Q2: must numbers reproduce Matlab (with D1/D3), or be corrected? Recommend correcting and documenting.
- Q3: is `savitzkyGolayFilt` a particular File Exchange function? Its sign convention is implied by `/(-dt)`.
- Q4: units of `metadata.acq.times.interval` (presumed seconds).
- Q5: should export keep omitting `pixel_size` by default?
- Q6: `babyExtractLineage` overwrites `area`; is the order extract then lineage the required one?

## 15. Porting notes
- One extraction engine: masks per cell, a registry of measures (skimage/scipy.ndimage), channel-keyed output; keep legacy field names via aliases so `max5` variants stay distinguishable.
- Store with NaN for missing in h5py, `(cells, time)` C-order; give a converter for Matlab `.h5` (transpose; decode uint16 JSON). Keep or adapt the `M/`, `D/` layout expected by `postprocessing.fit_gr_data` (it currently expects `(ntps,ncells)` and 1-based `posNum/trapNum/cellNum/mothers/daughterLabel`).
- Use `baby.io.save_tiled_image(layout=(1,None))` for export; always write lists for `cellLabels/buds`; keep 1-based position/trap/tp and file patterns.
- Disk/imfill equivalents: `skimage.morphology.disk`, `scipy.ndimage.binary_fill_holes`; note Matlab `strel('disk',r)` for r>=3 uses a decomposed approximation (inference), `std` uses ddof=1, `quantile` uses `method='hazen'`.
- Replace SLM spline with a documented scipy smoother, or default to the existing GP; offer both if numerical continuity matters.
- CSV: use pandas; an optional header/ID columns would be an addition, not parity.
