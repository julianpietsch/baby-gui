# 01. Persistent data model and serialisation

Paths are relative to `matlab/` in baby-gui (migration skeletons: `baby-gui-migration/matlab/`). Indexing is 1-based and image axes are (row=y, col=x) unless stated. "V" = verified in code, "I" = inference.

## 1. Purpose and files

| File(s) | Role |
|---|---|
| `@babyExperiment/babyExperiment.m` | Experiment class (folder-of-folders source), `loadobj`, derived properties. Base classes `MemAware` (handle + `getMemUsage`) |
| `@babyExperiment/{loadFrom,saveExperiment,saveTimelapse,saveTimelapseExperiment,copyExperiment}.m` | Persistence |
| `@babyExperiment/{returnTimelapse,loadCurrentTimelapse,createTimelapsePositions}.m` | Position creation and loading |
| `@babyExperiment/{changeRootDirAllTimelapses,clearSegmentationData,cropTimepoints,deleteAllData,setTimelapsesProperty,setChannelOffset,setBackgroundCorrection,compileMetaData,parseLogFile}.m` | Bulk mutation and metadata |
| `@babyExperiment{Bioformats,FileSeries,Omero}/` | Subclasses |
| `@babyTimelapse/{babyTimelapse,loadFrom,loadTimelapse,clearTrapInfo,initializeImageProperties,importResultFrom*}.m` | Per-position class |
| `@babyTimelapse{Bioformats,FileSeries,Omero}/` | Subclasses |
| `+BABYutil/{LinkedFile,AutoSaving}.m`, `MemAware.m`, `getCopyableProperties.m`, `external/relativepath/` | Support |
| `baby-gui-migration/matlab/` | Stub classes for old DISCO objects |

## 2. Object graph

`babyExperiment` (one `cExperiment.mat`) --`dirs{i}`--> `babyTimelapse` (one `<dirs{i}>cTimelapse.mat` per position). The experiment holds only one timelapse in memory at a time (`cTimelapse`, transient). Everything per-cell lives in the timelapse (`cTimepoint(tp).trapInfo(trap)`, `cellsToPlot`, `cellMothers`, `extractedData`); the experiment holds compiled results (`cellInf`), curation `marks`, groupings and metadata.

"Persisted" below means: not Transient, Dependent or Constant (MATLAB default `save`; same rule as `getCopyableProperties.m`). **Private and protected non-transient properties are persisted too**, e.g. `id_val`, `imcache_val`, `babyBrain_val`, `clearOldTrapInfo`.

## 3. Property tables

### 3.1 `babyExperiment` (`babyExperiment.m:16-74`)

| Name | Type / shape | Default | Persisted | Meaning; writers |
|---|---|---|---|---|
| `rootFolder` | char. Bioformats: char or cellstr. Omero: experiment suffix (e.g. `'001'`) | [] | yes | Image source. Constructors; `changeRootDirAllTimelapses`; `experiment_processing.m:102`; `convertToFolderExperiment`; Omero `copyExperiment` |
| `creator` | char | [] | yes | `getenv('USERNAME')` (Windows) else `whoami` output **including trailing newline** (`:128-132`) |
| `saveFolder` | char, absolute | [] | yes | Where all MAT files go. Constructors; `loadFrom`; `copyExperiment`; `OmeroServer.loadcExperiment`; `trackCells*` set it to `rootFolder` if empty |
| `dirs` | 1xP cellstr | [] | yes | Position names; the position index is the index into this. Constructor: non-hidden subdirs of `rootFolder` in `dir()` order (`:140-154`); if none, `cell(1)` = `{[]}` |
| `posTrapsTracked` | 1xP logical (scalar `0` until `createTimelapsePositions`) | 0 | yes | `createTimelapsePositions`, `trackTrapsInTime`, `identifyTrapsTimelapses`, `trackCellsOverlapDivide`, `loadobj` |
| `posSegmented` | same | 0 | yes | above plus `babySegment`, `clearSegmentationData` |
| `posTracked` | same | 0 | yes | `babySegment`, `trackCells*`, `mmRetrackCells`, `identifyTrapsTimelapses`, `clearSegmentationData`, `createTimelapsePositions`. Default position set for compile/extract/auto-select |
| `cellsToPlot` | cell(1) initially; then 1xP cell of copies of each timelapse `cellsToPlot` | `cell(1)` | yes | Written by `selectCellsToPlotAutomatic`, `autoSelectLineages`; **never read** (redundant copy) |
| `metadata` | struct or [] (section 9) | [] | yes | `parseLogFile`; subclass constructors |
| `marks` | struct: `marks.<name>` = Px1 cell, each `[]` or Nx2 uint16 `[trap, tp]` | [] | yes | GUI `setMark` (`babyGUI.m:854-900`). Names used: `forCuration`, `isCurated`. **`tp` is the GUI time index into `tpInds`** (`tpInds = find(timepointsProcessed)`, else `timepointsToProcess`), not the `cTimepoint` index; `exportCurated.m` reads it the same way |
| `cellAutoSelectParams` | struct or [] : `fraction, duration, framesToCheck, framesToCheckEnd, maximumNumberOfCells, includeDaughters, anyInLineage` | [] | yes | Only read in `selectCellsToPlotAutomatic`; no writer in repo |
| `cellInf` | 1xC struct array (section 8) | [] | yes | `compileCellInformation[ParamsOnly]`, `compileMetaData`, `deleteAllData` ([]), Omero `copyExperiment` ([]) |
| `chamberMap` | struct: `name -> vector of position indices` | `struct()` (no fields) | yes | Set by scripts (`experiment_processing.m:54`); read by `compileChambers` |
| `shouldLog` | logical | true (constructors) | yes | Logger enable |
| `pixelSize` | double, um/px | [] | yes | Copied from first timelapse at creation |
| `trapsPresent` | logical | [] | yes | same |
| `trapTemplates` | struct (section 4.3) | [] | yes | same; DISCO recovery |
| `trapTemplateChannel` | 1-based channel index | [] | yes | creation (not copied by the Omero creator) |
| `image_flipud` | logical | [] | yes | creation (not Omero) |
| `image_rotation` | degrees CCW | [] | yes | creation |
| `timepointsToProcess` | 1xT vector | [] | yes | creation, `selectTPToProcess` |
| `trackTrapsOverwrite` | - | [] | yes | **never used** |
| `channelNames` | cell of char (Nx1 or 1xN) | [] | yes | creation; `loadobj` back-fill; subclass constructors |
| `clearOldTrapInfo` (hidden) | 1xP logical | [] | yes | `createTimelapsePositions` (all false), `identifyTrapsTimelapses` (sets false); nothing sets true |
| `id_val` (protected) | char | `''` | yes | cached `id` |
| `imcache_val` (protected) | `ImageCache` handle or [] | [] | **yes** | set by GUI (`babyGUI.m:237`). Only its non-transient private `savedir_val` (a `LinkedFile`), `storage_class_val` ('uint8'), `storage_model_val` survive (`ImageCache.m:40-50`) |
| `babyBrain_val` (protected) | `BabyBrain` handle or [] | [] | yes | lazily created by `get.babyBrain` |
| `cTimelapse` | handle | [] | no (Transient) | current position. Setter clears `currentPos` when the value is not `isequal` (`:170-177`) |
| `currentPos` | int | [] | no | `loadCurrentTimelapse` |
| `logger_val` | `babyLogging` | [] | no | |
| `id` | char | - | Dependent | `id_val`, else derived from `metadata.acqFile`, running `parseLogFile('meta_only')` if needed (`:180-200`). `''` on failure |
| `logger`, `imcache`, `babyBrain` | objects | - | Dependent | `imcache` setter requires matching `id` |
| `nzstacks` | `containers.Map` channel -> n Z | empty | Dependent | if `metadata.acq` has `channels, zsections, positions`: `zsections.sections` if `channels.zsect` else 1 (`:232-253`) |
| `posTimes` | P x T minutes, or [] | - | Dependent | `metadata.posTimes`, else `metadata.logTimes` reordered to `dirs` by `logPosNames` when name sets are equal; 1 row is replicated to P rows (`:255-276`) |

`id` rule (`parseAcqFileIntoID`, `:334-359`): if `acqFile` matches `^.*AcquisitionData(<mic>)[/\\]Swain Lab[/\\](<user>)[/\\]RAW DATA[/\\](<year>)/(<month word>)/(<day digits>)[^/\\]*[/\\](<name>)[/\\].*$` then `id = <user>_<mic>_<year>_<month>_<day>_<name>`; otherwise `id` = the whole `acqFile` string. Special case: paths without `AcquisitionData<mic>` but matching the rest, dated before 2015-05-05, are treated as microscope `Batman`.

`BabyBrain` persisted state (`BabyBrain.m:11-40`): `channel`, `nstacks`, `modelsets`, `all_modelsets`, `status` ('asleep'/'awake'/'thinking'/'happy'), `last_status_update`, `config_val` (a `BabyConfig` value object: `modelset, version='v0.30.1'` and private `modelset_filter, camera, channel, zoom ('60x'), nstacks, zstacks, url`), `channel_nzstacks`, `ismatching`, `mset_channels`, `mset_nstacks`, `channelMap`. Transient: `last_update`, `session_id`, `session_modelset`. The experiment setter copies only `channelMap` and `config` (`babyExperiment.m:287-294`).

### 3.2 Experiment subclasses

| Class | Property | Type | Meaning |
|---|---|---|---|
| `babyExperimentBioformats` | `posImgFiles` | 1xP cellstr (or cell of cellstr if stacked) | image file per position |
| | `posImgIndices` | 1xP int | 1-based series index within that file |
| | `stackingArgs` | struct `StackAlong` ('T'/'Z'/'C'), `PosesPerStack` (0 = unset); [] if unstacked | |
| `babyExperimentFileSeries` | `readerArgs` | 2xN name/value cell | passed to `ImageReaderFileSeries` |
| `babyExperimentOmero` | `dataset` | `OmeroDataset` (persists `meta`, `use_omero_cache`, private `datasetId`, `pos_val`) | |
| | `fileAnnotation_id`, `logFileAnnotation_id` | numeric/[] | Omero attachment ids |
| | `segmentationSource` | `''`/`'Omero'`/`'Folder'` | `createExperimentFromDs` sets 'Omero' |
| | `archivedChannelNames` | cell, `{}` | never written |
| | `server` (Dependent) | = `dataset.database` | |

Creation defaults for Bioformats and FileSeries:
- `dirs`: Bioformats `pos001..posNNN`; FileSeries = reader position names.
- `channelNames`: every base channel name, followed by `<name>_%03u` for z = 1..maxnz for every channel (generated even when maxnz = 1).
- Synthetic `metadata`: `acqFile` (Bioformats: files joined with `;`; FileSeries: rootFolder), `acq` = `{channels:{names,zsect}, zsections:{sections:maxnz}, positions: 0x1}`, `posTimes` (P x T min, NaN padded), `date` 'YYYY-MM-DD' (argument, else first `\D(yyyy)(mm)(dd)\D` or `\D yyyy?mm?dd \D` match in the path, else dialog); Bioformats also `originalPosNames`.

### 3.3 `babyTimelapse` (`babyTimelapse.m:22-112`)

| Name | Type / shape | Default | Persisted | Meaning; writers |
|---|---|---|---|---|
| `timelapseDir` | char; `'ignore'` = `filename` entries are absolute paths. Bioformats: image file (or cell). FileSeries: root folder | [] | yes | constructor; `changeRootDir*`; re-pick dialog in `returnSingleTimepointRaw.m:88-103` |
| `cTimepoint` | 1xT struct array (4.1) | [] | yes | `loadTimelapse`, tracking, segmentation, GUI |
| `pixelSize` | um/px | 0.263 | yes | `initializeImageProperties` (dialog default 0.182) |
| `image_flipud` | logical | false | yes | same (`FlipImage`) |
| `image_rotation` | degrees CCW | [] | yes | same |
| `rawImSize` | [H W] | [] | yes | raw loaders |
| `scaledImSize` | [H W] | [] | yes | `= rawImSize` at init; `loadobj` fill |
| `imSize` | [H W] after flip/rotate | [] | yes | init / `applyStandardImageTransformation` |
| `trapsPresent` | logical | [] | yes | init |
| `trapTemplates` | struct (4.3) | [] | yes | init; DISCO recovery |
| `trapTemplateChannel` | int | [] | yes | init, `identifyTrapsTimelapses` |
| `cellsToPlot` | nTraps x maxLabel, logical/double; **(trap, cellLabel) selected** | constructor `sparse(100,1000)` | yes | `automaticSelectCells` (**replaces with dense double zeros(nTraps,5000)**), `autoSelectLineages`, GUI (`EditTracking.m:465-485`, `InitialiseControls.m:960`, `refreshPosImSeg.m:39`, `refreshTracks.m:25`, `babyGUI.m:567`), `clearSegmentationData` |
| `timepointsProcessed` | 1xT logical (some legacy trackers make double ones/`0`) | [] | yes | `loadTimelapse` (all false), `babySegment`, `selectTPToProcess`, `cropTimepoints`, `clearTrapInfo` (length `max(timepointsToProcess)`) |
| `timepointsToProcess` | 1xN indices into `cTimepoint` | [] | yes | `loadTimelapse`, `selectTPToProcess` |
| `extractedData` | 1xC struct array (7) | [] | yes | extract* functions, `extractMotherDaughterArea`, `deleteAllData` ([]) |
| `channelNames` | cellstr | [] | yes | loaders; folder timelapse sets `{searchString}` |
| `cellMothers` | nTraps x maxLabel; `cellMothers(trap,daughterLabel)=motherLabel`, 0 = none | `sparse(100,1000)` | yes | `babySegment`, `assignMothers`, `mmRetrackCells`, `trackCellsOverlapDivide`, GUI set/unset daughter, break/swap; may become dense/grow |
| `offset` | nCh x 2, pixels, per channel `[x y]`, positive shifts left/up | `[0 0]` | yes | `setChannelOffset`; `loadobj` pads |
| `BackgroundCorrection` | 1xnCh cell of flat-field images (multiplicative, applied to raw-size image) | `{[]}` | yes | `setBackgroundCorrection` |
| `BackgroundOffset` | 1xnCh cell of scalars (subtract before multiply, add back) | `{[]}` | yes | **no writer in repo** |
| `extractionParameters` | struct `extractFunction` (function handle), `functionParameters` | `defaultExtractParameters`: `@extractCellDataStandardParfor`, `{type:'max', channels:'all', nuclearMarkerChannel:NaN, maxPixOverlap:5, maxAllowedOverlap:25}` | yes | `setExtractParameters`, `extractCellData`. `functionParameters` is [] for basic (`extractCellParamsOnly`); mother-machine scripts use cell-of-names `channels`, optional `pixelSize`, `cStats` |
| `metadata` | experiment `metadata` + `posname`, `exptid` | [] | yes | overwritten on every `returnTimelapse` |
| `babyBrain_val` (private) | `BabyBrain` | [] | yes | |
| `logger`, `imcache` | handles | [] | no | |
| `temporaryImageStorage` | struct `channel=-1, images=[]` | | no | preload used by `returnSingleTimepoint.m:74` |
| Dependent: `defaultTrapDataTemplate` | empty sparse logical `trapImSize`, nzmax=min(size) | | | |
| `cellInfoTemplate`, `trapInfoTemplate`, `cTimepointTemplate` | templates (4) | | | |
| `cTrapSize` | `{bb_width=ceil((w-1)/2), bb_height=ceil((h-1)/2)}` of `positiveExamples`; [] without traps | | | setters of these dependents are no-ops |
| `trapImSize` | `2*[bb_height bb_width]+1`, or `imSize` without traps | | | |
| `nzstacks`, `babyBrain` | | | | `nzstacks` additionally filters channels active for `metadata.posname` |

### 3.4 Timelapse subclasses

| Class | Extra persisted properties |
|---|---|
| Bioformats | `posNum` (series index), `stackingArgs`; `reader` Dependent, `reader_val` transient |
| FileSeries | `posNum`, `readerArgs`; `reader` Dependent |
| Omero | `dataset` (`OmeroDataset`), `posNum`, `segmentationSource` (`''`; if `'Folder'` raw frames get `rot90` then `flipud`), `archivedChannelNames` (`{}`), `fileAnnotation_id`, `flipchannels` (logical per channel, `[]`; flips listed channels; **test `length>channel` skips the last listed channel**, `babyTimelapseOmero/returnSingleTimepointRaw.m:70-73`) |

## 4. Nested schema

### 4.1 `cTimepoint(tp)`

| Field | Type | Notes |
|---|---|---|
| `filename` | 1xK cell of char, or [] | Folder source only: basenames relative to `timelapseDir` (full paths if `'ignore'`; stray paths are stripped in place on read). [] for Bioformats/FileSeries/Omero, where the array index is the time point |
| `trapLocations` | 1xN struct `{xcenter, ycenter}`, or [] | pixels in the transformed image, x=col, y=row, 1-based; clamped to [1, imSize] by drift tracking. **No traps: `{xcenter:0, ycenter:0}`** (`trackTrapsThroughTime.m`, else branch) |
| `trapInfo` | 1xN struct (4.2) | same N and order as `trapLocations`; the trap index is the array index. N=1 without traps. May be empty for untracked timepoints |
| `trapMaxCell` | 1xN double | legacy; written only into `cTimepoint(1)` by `trackCells`/`importResultFromImage`. Superseded by `returnMaxCellLabel` |
| `server_error` | logical/[] | added by `babySegment` |

### 4.2 `trapInfo(trap)`

| Field | Type | Present | Notes |
|---|---|---|---|
| `cellsPresent` | 0/1 (double or logical) | always | template value is double 0 |
| `cell` | 1xM struct (below) | always | if no cells: **1x1 placeholder with empty fields** |
| `cellLabel` | 1xM uint16 (double from legacy/GUI paths) | always | parallel to `cell`. Labels unique per trap across time, >0. Empty trap: `[]`, `uint16([])`, or `0` (legacy `trackCells`) |
| `segCenters` | sparse logical trapImSize, or [] | always | legacy; never read |
| `cellOriginal` | copy of `cell` before first GUI edit (`cellInfoTemplate([])`, 0x0, if the trap was empty) | after GUI edit | `babyGUI.m:962-977` |
| `cellLabelOriginal` | labels matching `cellOriginal` | after GUI edit | kept in step by break/swap tracks |
| `modifiedon` | MATLAB datenum (`now`) | after GUI edit | |
| `baProbs` | single MxM; row=mother, col=daughter (I, from `assignMothers.m:53-58`) | if `keep_baprobs` | if the field exists, later segmentations reset it to [] |
| `error` | server value | on segmentation error | |
| `ellipseDims` | Mx2 [major minor] px (NaN padded) | if returned by BABY | |
| `cellVolumes` | 1xM or Mx1 px^3 (NaN padded) | if returned by BABY | |
| `refinedTrapPixelsInner` | logical image | legacy only | read by `findMotherIndex` 'refined_trap' |
| `phasemeans` | 1xM | scratch in `mmRetrackCells`, not stored back | |

Array-struct caveat: MATLAB struct arrays share one field set, so any optional field exists (possibly `[]`) on every element of that array once added anywhere in it. Treat `[]` as absent.

#### `trapInfo(trap).cell(c)`

| Field | Type / shape | Notes |
|---|---|---|
| `cellCenter` | 1x2 `[x y]` (single from BABY; double from GUI) | trap-image pixels, 1-based. BABY: `flip(server_centre+1)` (`babySegment.m:283`). **`importResultFromTrapImage` stores `[row col]`** (reversed) |
| `cellRadius` | scalar | mean of `cellRadii`; import: `sqrt(area/pi)` |
| `segmented` | **sparse logical** trapImSize (H x W), **outline pixels only, unfilled** | area = `imfill(full(segmented),'holes')` |
| `cellRadii` | 1xK | spline knot radii, px |
| `cellAngle` | 1xK radians | MATLAB image frame: `x = cx + r*cos(a)`, `y = cy + r*sin(a)` (y down). BABY conversion: `pi/2 - server_angle` |
| `modifiedon` | datenum | GUI edit |
| `autogen` | logical | true for GUI-interpolated outlines; reset on manual edit |
| `focusStack` | scalar: 1..nS, half steps between, 0.5 above first, nS+0.5 beyond last | GUI focus annotation (`EditTracking.m:25-75`) |
| `outline_error` | logical | `babySegment(keeperrors)`; `segmented` all false |
| `nucArea`, `distToNuc`, `cellRadiusFL`, `radiusAC` | scalar | legacy; only read by extraction |

Outline rasterisation (needed if only radii/angles are kept, but **store the mask**: it is authoritative): sort by angle, periodic cubic spline radius(angle) sampled at step `0.33/max(radii)` rad, `round`, clip to image (`+BABYutil/get_full_points_from_radii.m`); "cartesian" variant (mother machine / GUI checkbox) splines x and y against uniform t with `round(2.5*perimeter)` samples.

### 4.3 `trapTemplates`

`{positiveExamples: double h x w [x n]; negativeExamples: optional, same}`; `[]` if no traps. DISCO recovery stacks `trap1` and `trap2` (if different) along dim 3. `trapLocationsToCheck`/`ExclusionZones` (`[x y w h]`) exist only in the trap-selection GUI and are not persisted.

### 4.4 Other structures

- `lineageInfo`, `trapImages`: **no such persisted structure exists** (V, grep). Lineage is `cellMothers` plus `births/mothers/daughterLabel` in `extractedData`; `exportCurated` builds a temporary `l(ti).{mothers,currentdaughter}`. Trap images are cut on demand (`returnTrapsTimepoint`: window `center +/- bb`, padded with 1.2*mean(image)) and cached only by `ImageCache`.
- `importResultFromImage(mask,tp,dilate)`: cell label = mask value; builds `trapInfo` from template with `cellCenter=[rowmean colmean]`, outline = first `bwboundaries` contour. Broken: the single-trap function does not return `dilate` defaults for its caller (dilate_length is a required arg of `importResultFromImage` but optional below), and its size-mismatch error message references undefined `trap_seg_mask_stack`.

## 5. Behaviour: lifecycle and mutation

**Creation** (`createTimelapsePositions(poses, loadTimelapse args...)`): for each position `newTimelapse` -> `loadTimelapse` -> `saveTimelapseExperiment`. The first position's `pixelSize, image_flipud, image_rotation, trapTemplates, trapTemplateChannel, trapsPresent, timepointsToProcess` are copied to the experiment and forced onto later positions (mismatches only warn). Then all `pos*` flags and `clearOldTrapInfo` are reset to false for all positions, the experiment is saved, and, if no traps, `trackTrapsInTime` is run.

**Folder `loadTimelapse`**: asks for `SearchString` (default `Brightfield_002`); takes files in `timelapseDir` whose name contains `tif|png|TIF`, not starting `.`, and contains the search string; **lexicographic sort**; one time point per file. So `filename` holds only the matched channel and `channelNames={SearchString}`; no function in this repo adds further channels (older files may list several files per time point).

**Channel resolution**: folder: files whose name regex-matches `channelNames{ch}` (those with the maximum match length), stacked as Z; a missing channel gives zeros. `*.TIF` is read with `imread(...,'Index',i)` (stack page = file index). Other sources: exact reader channel name, else `^(.*)_(\d{3})$` = channel + Z index.

**Image transformation order** (`applyStandardImageTransformation.m`): flat-field -> resize raw to `scaledImSize` -> flipud -> pad with mean, bilinear rotate, crop -> shift by `offset(ch,:)` padded with mean.

**`returnTimelapse(i)`**: load file, DISCO fix, set `metadata = cExperiment.metadata` + `posname`, `exptid`; notify logger; attach `imcache`. Omero version first downloads `<pos>cTimelapse_<suffix>.mat`, asserts `dataset.pos` matches, and overwrites `channelNames` from the experiment.

**Bulk mutators** (each loads and re-saves every listed timelapse):

| Method | Effect | Caveats |
|---|---|---|
| `clearSegmentationData(poses)` | `cellMothers(:)=0`, `cellsToPlot(:)=false`, replace `trapInfo` at `timepointsToProcess` with templates sized by `trapLocations` of the first | keeps `timepointsProcessed` and `extractedData`; sets posSegmented/posTracked false for **all** positions |
| `clearTrapInfo` (timelapse) | `trapInfo` = template (1x1), `trapLocations=[]`, processed all false | |
| `cropTimepoints(poses)` | dialog start/end; slice `cTimepoint`, `timepointsProcessed` | `timepointsToProcess` is filtered but **not re-indexed** (bug if start>1); `marks` not adjusted; `nargin<2` check comes after dialog |
| `deleteAllData` | `extractedData=[]`, `cellInf=[]` | |
| `setTimelapsesProperty(poses,name,val)` | arbitrary assignment | |
| `setChannelOffset` | dialog per channel; sets `offset` | |
| `setBackgroundCorrection(img,ch,poses)` | `BackgroundCorrection{ch}=img` | |
| `selectTPToProcess` | sets both `timepointsToProcess`; pads/truncates `timepointsProcessed` to `endTP`, false outside the range | template timelapse is the last position |
| `setExtractParameters` | copies struct to each timelapse | |

`identifyTrapsTimelapses` also edits persisted state: optional clear of `trapInfo`, interactive trap picking at `timepointsToProcess(1)`, optional drift-based removal of traps.

## 6. Files written to disk

| File | Variable / content | Writer |
|---|---|---|
| `<saveFolder>/cExperiment.mat` | `cExperiment` | `saveExperiment.m` |
| `<saveFolder>/<dirs{i}>cTimelapse.mat` (name concatenated, flat folder) | `cTimelapse` | `saveTimelapseExperiment.m` |
| Omero: `<cache>/dataset_<id>` or `<cache>/tmp`: `cExperiment_<suffix>.mat`, `<pos>cTimelapse_<suffix>.mat` | same variables; uploaded as file annotations; `cTimelapse` transient is cleared during experiment save | Omero `save*` |
| `<file>.<n>.tmp` | temporary backup during a dummy Omero upload | `OmeroServer/updateFile.m` |
| `<saveFolder>/cExperiment_log_.txt` (Omero: `cExperiment_log_<suffix>.txt`) | append-only text log | `babyLogging.m` |
| `<cachedir>/ImageCache.txt` | one line: experiment `id` | `ImageCache.createLocalCache` |
| `<cachedir>/<pos>/trap_%03u_<channel>.png` | tiled time series (channels incl. `segoutline`, `segarea`: indexed PNG, value = cell label); PNG `Description`: `n_tiles; tile_array; image_dim; range:[a,b]; exptID; posID; trapID; channel` | `ImageCache.saveLocalTrapStack` |
| `<saveFolder>/chamberResults_<name>.h5` | `/args`, `/meta` (JSON as uint16), `/M/<field>`, `/D/<m>/<field>` | `compileChambers` -> `grData.saveData` |
| `<folder>/pos%03u_trap%03u_tp%04u_{<channels>,segoutlines}.png` | tiled PNG, JSON `Description` (`experimentID, position, trap, tp, pixel_size, channel, cellLabels, buds, focusStack, weight, tilesize, ntiles, layout`) | `exportCurated.m`, `save_tiled.m` |
| `<root><tail>.csv` | one `cellInf` field, precision 16 | `exportDataToCSV.m` |
| `<name>ch%2.2d_tp%6.6d.png` | trap montage | `exportStacks.m` |
| `AutoSaving` files | `.mat` with variable named after the file stem | see below |

MAT details (V):
- `save` is called with no version flag, so the format is the user's MATLAB default (normally v7; v7 cannot hold variables over 2 GB). Do not assume HDF5 (v7.3).
- Both files contain **classdef (MCOS) objects** plus function handles, `containers.Map`, `table` (in `metadata.acq`) and sparse matrices. **Tested since:** `scipy.io.loadmat` cannot decode these, but `mat-io` 1.0.2 (needs Python >= 3.11, numpy >= 2.2) correctly read MATLAB-written v7 and v7.3 samples containing user classes, handle objects (shared identity preserved), function handles, `containers.Map` and tables. It has not been tried on a real `cExperiment.mat`. See the migration plan, section 5.
- `babyTimelapse` declares `saveobj` in a `Static` block returning `copy()` (a base-class `babyTimelapse`, copying public properties only). I: MATLAB probably ignores a static `saveobj` (otherwise saving subclasses would fail on `posNum` etc.). Verify by inspecting a real subclass file.
- Omero `babyTimelapseOmero.saveTimelapse` is broken (undefined `cExperiment`).

`AutoSaving` (abstract handle class) + `LinkedFile`: `AutoSaving` stores `savefile` (LinkedFile), `objtype`; writes on creation and on each `LinksUpdated`; refuses plain `load` via `loadobj`. **No subclass exists in the repo (dead code).** `LinkedFile` is used only for `ImageCache.savedir` (and `AutoSaving`): persisted `relnamelist`, `basedirlist`, `filter_val`; it searches base-dir x relname combinations for an existing target, else prompts the user.

**Log file format**: each protocol writes `\n\n=====================\n<datestr(now)>\tStart <name>[ using parameters:\n<name: value lines>]`, then `<date>\tProcessing position <i> (<name>)` lines and free `logmsg` text, ending `<date>\tSuccessfully completed <name> in <time>.\n---------------------\n` (or `was cancelled by user` / `terminated with an error`). Never parsed back.

## 7. `extractedData` (per timelapse, one element per extracted channel)

All cell matrices are nCells x T (T = `length(timepointsProcessed)`; `extractCellParamsOnly` uses `length(timepointsToProcess)` for most), mostly sparse double with **0 = absent**. Rows are selected (`cellsToPlot`) cells sorted by trap.

| Group | Fields |
|---|---|
| Index (row) | `trapNum`, `cellNum` (=cellLabel); row or column vectors depending on function |
| Run info | `extractionParameters` (element 1) |
| Standard | `radius, area, eccentricity, mean, median, max5, std, min, proteinLocalization, imBackground, membraneMax5, membraneMedian, nuclearTagLoc, smallmean, smallmedian, smallmax5, distToNuc, nucArea, segmentedRadius, xloc, yloc, radiusFL` |
| Legacy serial variant adds | `cellHaloMedian, cellHaloMean, cellHaloQ95, imBackgroundDistant` |
| Params-only adds | `radiusAC` |
| Dilated adds | `max25p, outerArea, outerMax5, outerMedian, outerMean, membraneArea, membraneMean, imBackgroundOuter` |
| Stacks / NucLoc / MotherMachine add | `imQuantiles` (nQ x T dense), `max5px, max2p5pc, smallPeakConv, nucEstConv, nucEstConv3, nucEstConvDW, gaussianLoc*, ksOpt*, alphaRadius*, xtrap, ytrap, xpos, ypos`; MM: `nonTrapBackground` (1xT), trap-wise nTraps x T `trapX, trapY, trapNCells, trapBgdMean, trapBgdMedian, trapBgdArea`, and `innerMean, innerMedian, meanBlur, innerMeanBlur, meanLog*, meanShift, meanBlurShift, bgdvert, bgdleft, bgdright, pillmean, pillmedian` |
| `extractMotherDaughterArea` (element 1) | `area`, `daughterArea` (**int16, -1 = absent**), `daughterLabel` (uint16), `births` (sparse logical), `mothers` (sparse column, per row), optional `ellipseMajor, ellipseMinor, daughterEllipseMajor, daughterEllipseMinor, volume, daughterVolume` (sparse). Columns = actual time point up to the last processed. Bug: daughter `ellipseDims` minor is written into `daughterEllipseMajor` (`:115`) |

`xloc/yloc` are `cellCenter(1)/(2)`, i.e. within-trap x/y. The exact statistic definitions belong to the extraction component spec. A converter should copy **all** fields generically.

## 8. `cellInf` (experiment)

1xC struct = `extractedData` of all compiled positions concatenated row-wise (`compileCellInformation.m`). Element 1 extra fields:

| Field | Shape |
|---|---|
| `posNum`, `trapNum`, `cellNum` | 1 x nCells (`trapNum`/`cellNum` of elements 2..C set to []) |
| `mothers` | 1 x nCells if extracted |
| `extractionParameters` | struct; [] for all if `force` |
| `extractedTimepoints` | nCells x T logical |
| `timepointsNotProcessed` | sparse, `~extractedTimepoints` |
| `times` | nCells x T minutes (zero padded) |
| `date` | `metadata.date` |
| `annotations` | copy of `metadata` |
| `trapWiseTrapNum`, `trapWisePosNum` | column vectors (MM) |
| `imQuantiles` | nQ x T x nPos; `nonTrapBackground` nPos x T; `trap*` stacked over traps (in all elements) |

Positions with non-matching `extractionParameters` (`isequaln`) are skipped. A position's timepoints are ANDed with those of the first position. `compileMetaData` is a no-op (silently) when no times can be found, so `times/date/annotations` may be absent. `compileCellInformationParamsOnly` (superseded) produces only radius/loc/nuc fields plus `posNum`.

## 9. Metadata and log parsing

`parseLogFile(logFile, progress|'meta_only')`: log file = first `*log.txt` in `rootFolder`, then `saveFolder`, excluding `cExperiment_log.txt` (**does not exclude the real names `cExperiment_log_.txt` / `cExperiment_log_<suffix>.txt`**, so the app log can be picked up when no microscope log exists). Omero downloads it (via a non-existent `OmeroDatabase` property).

Log header regexes (until `^Experiment started at:`):

| Line | Captured |
|---|---|
| `^Microscope name is: (.*)$` | `microscope` |
| `^Acquisition settings are saved in:` | next line = full Acq path; the Acq file is looked for next to the log |
| `^Experiment details:` | following lines joined with newline = `comments` |
| `^Omero project:` | next line = `project` |
| `^Omero tags:` | next line; `([^,]+),` tokens (each tag needs a trailing comma) |

Body: `^------Time point_(\d)+-` (captures only the last digit, see open questions); `^Position:(\d+),(.*)$`; `^Channel:(.*) set at:(.*)$` (date `dd-mmm-yyyy HH:MM:SS`; first channel time per (tp,pos) is kept); `^Exposure time:(\d+)ms$` (first per channel/position); `^Switching pumps at (.*)[.] Fast`. `meta_only` stops at time point 2. Zero time points: warning, `metadata` unchanged.

Output fields of `metadata`: `experiment` (Acq filename minus `Acq.txt`), `username` (from `Swain Lab/<user>/RAW DATA`), `microscope`, `logFile`, `acqFile` (full recorded path), `comments`, `project`, `tags` (cell), `date` (**'yyyy_mm_dd'**, underscores), `logPosNames` (cell), `logExposureTimes` (struct channel -> Px1 ms), `acq`; full parse only: `pumpSwitches` (minutes), `logTimes` (P x T minutes since `times(1,1)`). Merge into existing metadata: the four `pumpSwitches, logTimes, logPosNames, logExposureTimes` are overwritten, other fields only if missing/empty.

Parser fragility (V): raises an error if the Acq path lacks `Swain Lab/<user>/RAW DATA` or does not end `Acq.txt` (`username{1}`, `experiment{1}` on empty match), which also aborts experiment construction. Missing (tp,pos) entries stay 0 and become large negative times.

`acq` (from `*Acq.txt`, section header lines then comma rows):

| Field | Content |
|---|---|
| `channels` | table: `names, exposure, skip, zsect, start, mode, gain, voltage` (name string, rest numeric, NaN default) |
| `zsections` | struct `sections, spacing, PFSon, anyz, drift, method` |
| `times` | struct `istimelapse, interval, ntimepoints, totalduration` |
| `positions` | table `name, xpos, ypos, zpos, PFSoffset, group` + one column per channel (duplicate names suffixed `_2`) |
| `npumps` | number from `Syringe pump details: N pumps.` |
| `pumpInit` | table `port, diameter, rate, direction, isrunning, contents` |
| `switchParams` | struct `volume, rate, nchanges, switchtimes, switchto, switchfrom, pumpflow` (matrix) |

Omero experiments take `metadata = dataset.meta`, lifting `logfiledata.*` to top level and renaming `acqfiledata` to `acq` (`babyExperimentOmero.m:84-97`); fields may be the strings `'missing'`/`'parse_error'`.

`compileMetaData(extractedTimepoints)`: ensures `posTimes`, determines processed time points per position, pads/truncates to the `cellInf` width, indexes by each cell's `posNum`.

**GUI time axis**: only `metadata.logTimes` is used, and only if its size is `[numel(dirs), numel(timepointsProcessed)]` (`babyGUI.m` `set.currentPos`); hours if max>600. Bioformats/FileSeries `posTimes` are therefore never shown.

## 10. Paths and root relocation

- All paths are stored absolute: `rootFolder`, `saveFolder`, `timelapseDir`. Only folder-source `filename` entries are relative.
- `loadFrom(path, update_savedir, copy_disco)`: if `saveFolder` differs (string compare against the file's folder or `pwd/folder`) asks to update it; `'Yes'` sets it and immediately re-saves; `'Cancel'` errors. **`OmeroServer.loadcExperiment` always overwrites `saveFolder`.**
- `changeRootDirAllTimelapses(poses,newRoot)`: `rootFolder=newRoot`, each `timelapseDir=fullfile(newRoot,dirs{i})`, saves all. Backslashes are converted only in the dialog prompt. **Wrong for FileSeries**, whose `timelapseDir` must be the root itself (not overridden).
- Bioformats override: acts only if files are missing; splits all paths on `\` or `/`, finds the common leading component, asks for a new shared root, verifies every file, rewrites `rootFolder` and each `timelapseDir` (matched by old value). Same logic is duplicated in `experiment_processing.m:72-118`.
- Missing image at read time: modal retry/re-pick loop that changes `timelapseDir` in memory (calls undefined `selectGUIWithWait`).
- `copyExperiment(newdir)`: copies every `<dir>cTimelapse.mat` (errors if one is missing), sets `saveFolder`, saves the experiment; the old log is not copied. Omero version copies to a new suffix (optionally dropping `extractedData`, `cellInf`).
- `convertToFolderExperiment(saveFolder)`: Omero -> base class, `rootFolder=saveFolder=saveFolder`, `timelapseDir=saveFolder/<pos>`; images are not downloaded.
- `relativepath(tgt, base)` (BSD, third party): returns `./...` or `../...`; used only by `LinkedFile.uiAddFile` (`pathlib`/`os.path.relpath` replaces it).

## 11. Load-time backward compatibility

`getCopyableProperties`/`copyprops` copy the **intersection** of field names, so unknown legacy properties are silently dropped. Subclass `loadobj` passes `load_class_name` to the base loader.

| Where | Rule |
|---|---|
| Experiment `loadobj` (`babyExperiment.m:361-416`) | empty `channelNames` and non-empty `dirs` -> take from position 1 timelapse (requires the stored `saveFolder` to be valid); empty `clearOldTrapInfo`, `posSegmented` -> all false; empty `posTrapsTracked` -> `= posSegmented`; warn if `shouldLog` false |
| Timelapse `loadobj` (`babyTimelapse.m:410-459`) | empty `timepointsToProcess` -> `1:numel(cTimepoint)`; `BackgroundCorrection == {[]}` -> one [] per channel; pad `offset` with zero rows; empty `scaledImSize` -> `imSize` |
| `get.id` | Batman path rewrite |
| `returnSingleTimepointRaw` | strip directories from `filename` |
| GUI | pads `cellsToPlot`, `cellMothers` rows to nTraps; 3-D (cell) `cellsToPlot` on experiment reset in auto-select |
| `removeCell` | tolerates cells without labels |

**DISCO migration** (needs the `baby-gui-migration` folder on the path; detected by `isprop(obj,'recovered_data')` and `disco_baby_map` existing). Stubs (`experimentTracking[Bioformats|FileSeries|Omero]`, `timelapseTraps[Bioformats|FileSeries|Omero]`, `cellVision`, `cellMorphologyModel`) simply keep the raw saved struct in `recovered_data`. Class map:

| Old | New |
|---|---|
| `experimentTracking{,Bioformats,FileSeries,Omero}` | `babyExperiment{...}` |
| `timelapseTraps{,Bioformats,FileSeries,Omero}` | `babyTimelapse{...}` |

No field renames: same-named properties are copied; everything else is lost. Old `cExperiment.mat` may contain a second variable `cCellVision`; its `recovered_data.cTrap.trap1/trap2` become `trapTemplates.positiveExamples`. A DISCO timelapse gets `trapTemplates` from the experiment (in `returnTimelapse`; `babyTimelapse.loadFrom` alone leaves it empty).

## 12. Interactions

- Writers of persisted data: GUI (`babyGUI`: autosaves timelapse on position change/close when `haschanged`, experiment when `expthaschanged`; `autosave=true`), `babyCreateGUI` (`createTimelapsePositions`), `cTrapSelectDisplay` (trap locations), processing methods (segment, track, extract, lineage, compile), scripts (`experiment_processing.m`).
- Readers: `ImageCache`, `posOverviewGUI`, `exportCurated`, `grData`, CSV export.
- `babyLogging` listens to events `PositionChanged, LogMsg, TimepointChanged, TrapChanged`.

## 13. Defects, dead code, MATLAB-only workarounds

- `babyExperimentOmero` constructor tests `nargin<3` with 2 parameters: **`expName` is always replaced by `'001'`** (`:59`).
- `loadFrom`: `if nargin<2, copy_disco=''` should be `<3`; calling with 2 args on a DISCO file errors.
- `removeCell` and GUI add-cell change `cell`/`cellLabel` but not `ellipseDims`, `cellVolumes`, `baProbs`: **rows can be misaligned** (consumers only check counts).
- Re-segmentation overwrites only the fields it produces: stale `cellOriginal`, `modifiedon`, and, for now-empty traps, `ellipseDims/cellVolumes` persist.
- `removeCell` of the last cell resets to template, falling back to undefined `parse_struct` when extra fields exist (would error).
- `babyGUI.setMark` for Omero uses non-existent `cExperiment.OmeroDatabase/omeroDs`; same in `parseLogFile`, `loadFrom` of GUI title, `exportCurated`. `babyLogging` calls missing `uploadLogFile`.
- Unresolved references in repo (grep): `OmeroDatabase`, `babyExperimentSamples`, `babyTimelapseSamples`, `experimentSampleStats`, `selectCellSelectParamsGUI`, `uploadLogFile`, `parse_struct`, `settingsdlg`, `addArchiveTag`, `writeOmeroLog`, `alternativeDist`, `selectGUIWithWait`, `savejson`, `DataHash`, `experimentInitGUI` (some are external libraries). Consequences: legacy `trackCells` cannot run.
- `importResultFromTrapImage` centre order is [row col], unlike all other paths.
- `createTimelapsePositions`' `positionsToIdentify`-style subset still resets flags for all positions.
- MATLAB-only, do not port: handle/`loadobj`/`copyprops` machinery, `getMemUsage`, no-op setters, transient handle injection, `AutoSaving`.

## 14. Open questions

1. Time-point regex `(\d)+` keeps only the last digit in MATLAB token capture (I); if so `timepoint` is wrong beyond 9 and progress/`timesInMinutes` indexing would break. Verify against a real log and `metadata.logTimes`.
2. Minutes conversion uses `datevec` of a datenum difference times `[0 0 1440 60 1 1/60]`; check the day component on real output. Python should simply use `(t - t0).total_seconds()/60`.
3. Which `.mat` versions and which legacy variants (multi-file `filename`, `'ignore'`, DISCO) exist in users' archives?
4. Is `saveobj` (static) ever invoked (section 6)?
5. `baProbs` axis meaning and `cellVolumes` units should be confirmed against the BABY server code (`baby` python package).

## 15. Porting notes (suggestions)

- **Converter**: (superseded by the migration plan section 5, which uses `mat-io` first and keeps this only as a fallback) stage 1 in MATLAB (needs the classes, plus migration stubs): load with `babyExperiment.loadFrom(f,'No','No')` semantics, export plain structs to v7.3 (tables -> struct of arrays, function handles -> `func2str`, Maps -> key/value arrays, datenum -> ISO string or epoch); stage 2 Python writes the final HDF5. Pure-Python MCOS decoding is a risk to prototype first.
- Keep one HDF5 per position plus an experiment file (mirrors current I/O and partial saves); add `schema_version`; write atomically.
- Store times 0-based in Python but record the conversion for every index-valued item: `timepointsToProcess`, `marks` (first map GUI index -> `cTimepoint` index), `trap`/`pos` indices, `posImgIndices`, `posNum`, `trapTemplateChannel`, `cellCenter`/`trapLocations` (subtract 1). Keep cell labels unchanged (0 = none).
- Suggested layout: `/trap_locations` (T x N x 2, NaN if untracked); a flat cell table (`tp, trap, label, cx, cy, radius`, knots padded or ragged offsets, flags `autogen, focus, outline_error, modifiedon`, ellipse, volume); outlines as CSR-style pixel index arrays with offsets (gzip); a parallel `original` table plus per-(tp,trap) `modifiedon`; `cellMothers` and `cellsToPlot` as (trap,label[,mother]) lists; `baProbs` ragged; `extractedData`/`cellInf` as per-channel groups of compressed or COO datasets, preserving 0 and -1 sentinels explicitly.
- Fix on conversion: realign or drop `ellipseDims/cellVolumes/baProbs` whose length differs from `cellLabel`; strip newline from `creator`; normalise `date`; normalise empty-trap forms to "no rows".
- Store image paths relative to a single root with a search list, replacing per-file absolute paths and the three relocation routines.
