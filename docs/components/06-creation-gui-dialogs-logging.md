# 06 - Experiment creation GUI, auxiliary windows, dialogs, logging, command-line-only workflow

Porting specification. Paths are relative to the repo root. "Verified" = read in the code; "(inferred)" = deduced, not run (no Matlab available).

## 1. Purpose and files

| File | Role |
|---|---|
| `matlab/@babyCreateGUI/{babyCreateGUI,initialiseControls}.m` | New-experiment dialog (the only creation GUI; Bio-Formats files only) |
| `matlab/@cTrapSelectDisplay/*` | Interactive trap add/remove on one time point |
| `matlab/@babyExperiment/identifyTrapsTimelapses.m` | Loops positions through cTrapSelectDisplay (+ drift exclusion) |
| `matlab/@posOverviewGUI/*` | Read-only live view of segmentation progress |
| `matlab/@babyLogging/babyLogging.m`, `+loggingEvents/*`, `logmsg.m` | Log file, progress bars, cancel |
| `matlab/external/progress/Progress.m` | Java Swing stacked progress bars |
| `matlab/+BABYutil/{uiFile,uiLinkedFile}.m` | Path label + "Change..."/"Set" button widgets |
| `matlab/experiment_processing.m` | Cell-mode script that *is* the processing UI today |

GUI entry points (verified by grep): `babyCreateGUI` and `babyGUI` (README, "Quick start"). `posOverviewGUI` is opened only by `babyTimelapse.babySegment`; `cTrapSelectDisplay` only by `identifyTrapsTimelapses` (both reachable otherwise only from the prompt). `experimentInitGUI` (used by `experiment_processing.m:4`) **does not exist** in the repo. `babyGUI` contains no calls to segmentation, trap selection, tracking, extraction or compile (only `exportStacks`, `autoSelectLineages` for the current trap).

## 2. babyCreateGUI

`babyCreateGUI()` -> `this.initialiseControls()` blocks (`uiwait`) and on success sets `this.cExperiment` (a `babyExperimentBioformats`). `obj = babyCreateGUI` is the only way to keep the result; it is also saved to `<saveFolder>/cExperiment.mat`.

### 2.1 Closure state (`initialiseControls.m:3-30,97,160-161`)

| Var | Initial | Meaning |
|---|---|---|
| `posImgFiles` | `{}` | absolute image file paths, in add order (duplicates allowed) |
| `posNames` | `{}` | per file, cell of series names from Bio-Formats |
| `imgFile`, `reader` | `''`, `[]` | file of the open `ImageReaderBioformats` |
| `rawImg` | `ones(512,512)` | current raw plane, unflipped, unrotated |
| `imgW,imgH` | 512,512 | displayed (zoomed) size in px |
| `trapImg` | `ones(80,80)` | trap template (double, raw intensity units, flipped+rotated, unzoomed) |
| `trapchannel`, `trapzsect` | numeric 1, 1 | channel name / z index recorded when a trap is drawn |
| `pps_values` | 0 | "poses per stack" value for each popup entry |

Constants: label h `lh=15`, popup h `sh=20`, control h `ch=30`, spacing `sp=3`, slider `20`, screen pad 70, control panel width 300, min height 500.

### 2.2 Layout

Window: non-modal `dialog`, title **"Create new cExperiment..."**, centred on screen. Geometry (`:410-433`, px, origin bottom-left): `ctrlH = max(500, imgH+46)`; window `W = imgW+332`, `H = ctrlH+6` (512 image: 844 x 564). Re-run whenever the displayed image size changes.

| Element | [x, y, w, h] |
|---|---|
| control panel (tab panel) | [3, 3, 300, ctrlH] |
| image axes (no ticks, y down) | [329, Hpad+46, imgW, imgH], `Hpad=round((H-imgH-46)/2)` |
| y slider (disabled) | [306, img.y, 20, imgH] |
| x slider (disabled) | [329, img.y-23, imgW, 20] |
| t slider | [329, img.y-46, imgW, 20] |
| labels "xy", "t" | [306, img.y-23, 20, 20], [306, img.y-46, 20, 20] |

```
+-- Create new cExperiment... -------------------------------------------------+
| [Files|Traps|Metadata|Settings|Process]   |  |                             |
|  (tab panel, 300 wide)                    |y |      image (imgW x imgH)    |
|                                           |  |                             |
|                                           |xy[=========x slider==========]  |
|                                           |t [=========t slider==========]  |
+------------------------------------------------------------------------------+
FILES (VBox, spacing 3; heights)          TRAPS (VBox)
 15  "Folder to save results to:" (bold)   20  [ ] Use traps?
 30  [path text .............][Change...60] 30 [Draw trap...][...done]
 30  [Add file...][Remove file]            *   +-panel: template image (aspect fit)-+
 *   [listbox: full file paths       ]         |                                    |
 22  [ ] Stacking axis: [T v][Position-wise v]  (widths 3:1:3)
 20  [ ] Flip image?                      METADATA (VBox)
 15  "Rotation:"   20 [None v]             20  Date           [edit        ]
 15  "Position:"   20 [None v]             20  Time interval  [edit        ]
 15  "Channel:"    20 [None v]             20  Pixel size     [1           ]
 15  "Z section:"  20 [None v]             *   table: Channel ID | Label*
 15  "Time point:" 20 [None v]             *   table: Position | ID | Label*
 15  "Zoom:"       20 [1x v]               *   table: Group* | Positions
                                           30  [Add][Remove]
SETTINGS: empty (comments only)           (* = editable column / flexible height)
PROCESS: 45 [Create...] 45 [Segment...] 45 [Curate...] 45 [Extract...] filler
```

### 2.3 Control inventory

No control has a tooltip.

| Control | Type / options / default | Initially | Callback -> effect |
|---|---|---|---|
| save folder | `uiFile(filter='/', file=pwd, relDir=pwd)` | cwd | "Change..." -> `uigetdir(relDir)`; label shows path relative to cwd if no `..`, wrapped at `/` every 50 chars |
| Add file... | button | on | `addFile` (2.4) |
| Remove file | button | off | removes selected file; selects previous; disables itself and t slider when list empty |
| file list | listbox, full paths | empty | none (selection only matters for Remove; it does **not** change preview) |
| Stacking axis: | checkbox | off | enables axis + per-stack popups; recomputes per-stack options |
| axis | `T`,`Z`,`C` | T, disabled | `updateReaders` (options only) |
| per stack | "Position-wise", then "N in stack" for every divisor N>1 of total position count | disabled | none |
| Flip image? | checkbox (up-down flip) | off | redraw |
| Rotation: | None, 90, 180, 270 (CCW, degrees) | None | redraw |
| Position: | all series names of all files, concatenated | "None", disabled | `updatePosition` |
| Channel: | current series' channel names (`channelN` if blank) | disabled | reload plane |
| Z section: | 1..nz | disabled | reload plane |
| Time point: | 1..nt | disabled | sets t slider, reload |
| t slider | 0..1; `tp = round(v*(nt-1)+1)` (live, PostSet) | disabled; enabled after Add | sets popup, reload |
| x/y sliders | | always disabled | empty callback |
| Zoom: | 1/4x, 1/3x, 1/2x, 1x, 2x, 3x, 4x | 1x, disabled | redraw (window resizes) |
| Use traps? | checkbox | off | on: enable Draw; off: disable and reset template to `ones(80,80,3)` (preview not refreshed) |
| Draw trap... | button | off | rubber-band (2.5) |
| ...done | button | off, never enabled | `endTrapDraw` |
| Date | edit, '' | on | `datetime(str,'Locale','system','Format','yyyy-MM-dd')`; rewrites as yyyy-MM-dd; on failure errordlg `Date should be specified as "yyyy-MM-dd"` |
| Time interval | edit | on | **never read** |
| Pixel size | edit, `1`; overwritten with `reader.pixelSize` (um) when present | on | |
| 3 tables, Add, Remove | placeholders; never populated; callbacks `@(~,~) 1` | | **no function** |
| Create... | button | on | `checkValidity` |
| Segment..., Curate..., Extract... | buttons | on | **no callback (stubs)** |

### 2.4 Workflow / state machine

```
EMPTY --Add file--> PREVIEW --(edit options / draw trap / metadata)--> PREVIEW
  ^                   |  --Remove last--> EMPTY
  |                   +--Process > Create...--> checks --fail: errordlg--> PREVIEW
                                             --ok--> read controls, close window
                                                  -> construct experiment (may prompt for date)
                                                  -> createTimelapsePositions (progress bar + log)
                                                  -> SAVED (cExperiment.mat + one cTimelapse per position)
window closed at any time -> cExperiment stays empty, nothing written
```

**Source types.** Only "file(s) readable by Bio-Formats". Not offered in any GUI:
| Source | Call (command line only) |
|---|---|
| folder of per-position folders | `babyExperiment(rootFolder,saveFolder)` (folder dialogs if omitted), then `createTimelapsePositions` -> `inputdlg` prompts (section 5) |
| file series | `babyExperimentFileSeries(root,save,'date',d,'template',...,'pixelSize',...,'timeInterval',...,'times',...,'ext',...)` |
| OMERO | `OmeroServer.createExperimentFromDs(dataset,expName,'pixelSize',..,'trapChannel',..,'useTraps',..,'rotation',..)`; prompts for name (section 5) |

**addFile** (`:317-343`): `uigetfile('*.*','Select image file(s)...','MultiSelect','on')`; each file is opened only to get `posNames`; lists appended; Remove and t slider enabled; position list refreshed. Bad files raise an uncaught error.

**updatePositionList**: names = all series names. Keeps previous popup *index* (not name) if in range else 1. Empty -> "None", disabled, reader deleted, blank image (channel/z/t popups stay stale).

**updatePosition** (`:435-492`): open reader for the file owning the selected position; `reader.pos` = series index within file; set pixel size. `imageSize = [X Y Z C T]`. Zoom reset to 1x, or if X>maxW or Y>maxH (`maxW=screenW-332`, `maxH=screenH-99`) the largest zoom strictly below `min([maxW maxH]./[X Y])` (else 1/4x). Channel: keep same name if exactly one match; else first containing `field|phase|dic|tl` (case-insensitive); else first. Z: keep index if in range else 1. Time: 1.

**updateImage**: `flipud` -> `rot90(img,k)` -> `imresize(zoom)` (bicubic default) -> resize window if needed -> linear min-max to [0,1] (skipped if flat) -> gray. Same flip-then-rotate order as `applyStandardImageTransformation`.

**Stacking** affects only the construction, not the preview or Position list. `PosesPerStack=0` = stack all files position-wise along the axis; `N>0` = group N consecutive series of **one** file (`ImageReaderBioformatsStack` asserts single file and `npos mod N == 0`; all files need equal npos, pixel size and dims except axis and C).

**checkValidity** (`:616-629`):
| Condition | Message |
|---|---|
| `reader` empty | "A valid image needs to be specified" |
| save folder not a folder | "A valid save folder needs to be specified" |
| pixel size not numeric | "An invalid pixel size has been specified" - **missing `return`, proceeds with NaN** |

**Construction** (`:291-314`):
```
dostacking -> babyExperimentBioformats(imgfiles,savedir,'StackAlong',dim,'PosesPerStack',n,'date',date)
else       -> babyExperimentBioformats(imgfiles,savedir,'date',date)
createTimelapsePositions('PixelSize',px,'ImageRotation',0|90|180|270,'FlipImage',flip,
   'TrapsPresent',usetraps,'TrapTemplate',trapImg,
   'TrapTemplateChannel',sprintf('%s_%03u',trapchannel,trapzsect))
```
Constructor (`babyExperimentBioformats.m:88-177`): pixel size must be equal across files (assert "Pixel sizes must not differ between image files"); `dirs = pos001..posNNN`; `channelNames` = sorted union of base names, then `<name>_001..<name>_<maxnz>` for each; `metadata` = `acqFile` (files joined `;`), `acq`, `originalPosNames`, `posTimes` (nposes x nT, minutes, NaN padded), `date`. Date: if not passed, regex `\D(\d{4})(\d{2})(\d{2})\D` or `\D(\d{4})\D(\d{2})\D(\d{2})\D` on the path, else `inputdlg('Enter date of acquistion in YYYY-MM-DD format:','Enter date')`; errors "a date must be specified to continue" / "a valid date must be specified to continue". `creator` = `USERNAME` or `whoami` output (with trailing newline).

`createTimelapsePositions`: per position new timelapse, `loadTimelapse`, first position's pixel size / flip / rotation / template / channel / trapsPresent / timepointsToProcess copied to experiment and reused (warnings if a later one differs), save; then `posTrapsTracked, posSegmented, posTracked, clearOldTrapInfo` = false arrays; save experiment. **If no traps, `trackTrapsInTime(poses)` is run automatically** (creates one whole-image pseudo-trap, trapLocation (0,0)). Creating with traps does *not* select or track traps: that is a separate command-line step.

### 2.5 Trap template drawing (`:558-604`)

Draw disables itself, sets crosshair, `waitforbuttonpress` then `rbbox` drag. Rect converted to image-axes coords (top-left origin), divided by zoom, `w,h -> 2*floor(v/2)+1` (odd), `x,y -> round`. Template = `flip/rotate(rawImg)(y:y+h-1, x:x+w-1)` (1-based, no half-pixel correction). No bounds check (drag outside image raises; a key press also satisfies `waitforbuttonpress`). Channel name and z index recorded. Preview aspect-fit, min-max normalised. One template only; redraw replaces; no way to load/save templates or negative examples.

## 3. Trap selection: identifyTrapsTimelapses + cTrapSelectDisplay

### 3.1 Flow (`identifyTrapsTimelapses.m`)

`identifyTrapsTimelapses(cExp, positions=all, TrackFirstTimepoint=[], ClearTrapInfo=cExp.clearOldTrapInfo, trapChannel=[])`

1. If TrackFirstTimepoint empty: `questdlg`, title "track first timepoint to remove drift?", buttons "track first timepoint" / "no thanks" (default no). Body: "Would you like to track the first timepoint to find drift and use this to try and rule out traps that will be lost due to drift? This will delete any cell information in the first timepoint submitted.This is only useful if selecting traps in numerous positions and if the experiment has a reasonably large drift and if you only want analyse positions present for the whole duration." + "in any case, regions in which the software is not automatically detecting traps, for drift or because they are too close to the edge are shown as red boxes."
2. Log protocol "selecting traps". Per position: load; if ClearTrapInfo: `clearTrapInfo`, reset posTrapsTracked/Segmented/Tracked flags; skip if no traps.
3. Exclusion zones as `[x y w h]`, built at i=1 (`Bx=round(tw/3)`, `By=round(th/3)`, image W,H): top `[1,1,W-1,By]`, left `[1,1,Bx,H-1]`, right `[W-Bx,1,Bx-1,H-1]`, bottom `[1,H-By,W-1,By-1]`.
4. Open `cTrapSelectDisplay(cTimelapse, timepointsToProcess(1), trapTemplateChannel, zones)`; `uiwait(figure)`. **Closing the window = accept.** No OK/Cancel/back.
5. For i==1 with drift tracking: `trackTrapsThroughTime`; drift = `mode(last - first)` of x and of y trap centres; append zone on the side traps drift towards (width `|dx|+Bx[-1]`, height `|dy|+By[-1]`, `:126-145`); delete now-excluded traps (not pre-existing ones) from tp1 `trapLocations` and `trapInfo`. No re-selection window is opened despite the help text.
6. Save timelapse; log success/error.

### 3.2 cTrapSelectDisplay window

Default Matlab figure (with menu/toolbar, default size), title = `cTimelapse.getName`; one axes, no ticks, image via `imshow(...,[0 1])`.
Errors: not trapsPresent -> errordlg "This timelapse does not contain traps so this function will not work"; no `positiveExamples` -> error "Trap templates have not yet been defined for this cTimelapse".

```
+-- <timelapse name> --------------------------+
|  grayscale position image                    |
|  traps: squares of side 2*bb+1 brightened    |
|  x1.5 (bb = ceil((template-1)/2))            |
|  [red rectangles = exclusion zones]          |
+----------------------------------------------+
```
Rendering (`:115-153`): mask = union of boxes centred at `round(ycenter,xcenter)`, clipped at edges; `im(mask)*=1.5`; then whole image min-max normalised. Red rectangles are re-added on every redraw (accumulate).

**Initialisation**: `cc` = prediction image (computed once, cached); detect (only if the tp has no traps); remove excluded auto-detected traps; re-save.

**Detection** (`identifyTrapLocationsSingleTP.m`): image padded by (bb_h,bb_w) with median; `normxcorr2` with each positive template (mean), minus mean of negative templates if any; cropped by 2*bb each side; disk(1) filter. Peak picking: threshold `max(0.05, q95)`; repeatedly take max, zero a box of half-size `floor(1.2*bb)`; after first, threshold `max(nanmedian(maxima)-2*iqr(maxima), q95)`; stop if fewer positive pixels than box area.

**Bindings**
| Input | Action |
|---|---|
| Left click on image (also shift-, double-click) | add trap at rounded point; snap it to max of `cc` within a window of half-size `round(bb/3)` |
| Right click (also ctrl-click; `SelectionType=='alt'`) | remove the trap nearest (Euclidean, no distance limit) |
| `h` | `helpdlg` showing the class help text |
| close window | accept |

No drag, undo, zoom-specific or other keys. Manual adds are allowed inside exclusion zones. Each click immediately writes `cTimepoint(tp).trapLocations` and **resets all `trapInfo` at that time point to blank** (cell data destroyed), and logs `Add trap at x  y` / `Remove trap at x  y`. Coordinates: 1-based pixels of the transformed position image, x=column, y=row.

**Trap identity across time.** Not handled in this window. Trap index = array position at the selection time point; `trackTrapsInTime` propagates the same ordering to every time point (`trackTrapsThroughTime.m`): whole-pixel FFT cross-correlation of the central region (crop margin `floor(size*(1-image_frac))`, image_frac 0.8, per side) of each frame against a reference frame; `new = ref_location - shift`, clamped to the image; jumps > `huge_move` (default `[bb_w/2, bb_h/2]`) reuse the previous shift; reference reset every `image_reset_time`=80 frames or when accumulated shift exceeds bb. It replaces `trapInfo` on tracked frames unless `preserve_trap_info`. Traps cannot be added at later time points.

## 4. posOverviewGUI (segmentation viewer)

`posOverviewGUI(cTimelapse, channel=first name matching ^\w+_\d*$ else 1)`, subclass of MemAware.
```
+-- Segmenting... - <date> - <experiment> --+   height 0.8*screen, width = H*imW/imH, centred
| single axes, 2 px margin, MenuBar none    |
+-------------------------------------------+
```
No controls, no mouse/key handling. State: `ctp` (setter redraws), `channel` (setter clears cache), `alphascale=0.8`, `darkscale=0.7`, `showcells=true`, `fillcells=false`, cache `uint8 [H W T]` (whole time lapse; `maxcachetps=100` unused). (`strcat` strips trailing blanks, so the real title spacing is "Segmenting... -date -exp".)

`addTP(tp,img)`: normalise by quantiles 0.0001/0.9999, clip, store uint8 (no-op if already cached). Draw: `0.8*cache/255`; pixels outside all trap boxes x0.7; for each cell's `segmented` outline mask, `rgb = 0.8*colour + 0.2*sqrt(gray)`. Colour = `jet(100)` shuffled once, index `mod(label-1,100)+1` (the cross-trap offset is commented out).

Used by `babySegment` (default `showGUI=true`): image added as it is downloaded, view advanced after each time point's results are stored, window deleted at the end. Closing it is an informal cancel: next access fails ("terminated by user..." or an invalid-handle error, since `isvalid(pgui)` tests the object, not the figure) (inferred).

## 5. All other dialogs (outside babyGUI)

| Where | Dialog | Text / fields / defaults | Cancel |
|---|---|---|---|
| `babyExperiment.m:105,117` | 2x uigetdir | "Select the Root of a single experimental set containing folders of multiple positions"; "Select the folder where data should be saved" | returns 0 (test is `isempty`, so not caught) |
| `babyTimelapse.m:141` | uigetdir | "Select the folder containing the images associated with this timelapse" | |
| `loadTimelapse.m:33` | inputdlg "SearchString" | "Enter the string to search for the brightfield/DIC images", `Brightfield_002` | error |
| `initializeImageProperties.m:60` | questdlg "Traps Present" (image shown in a figure) | Yes/No, default Yes | No |
| `:102` | inputdlg "Rotation" (only if traps) | degrees CCW to orient trap opening left, `0` | error |
| `:120` | inputdlg "Pixel Size" (tex) | um; "for swainlab microscopes at 60x ... 0.182", `0.182` | error |
| `babyExperiment{Bioformats:166,FileSeries:109}` | inputdlg "Enter date" | YYYY-MM-DD | assert |
| `returnSingleTimepointRaw.m:98` | `selectGUIWithWait` (5 s, yes / retry old location) then uigetdir "Select the correct folder for: <dir>" | loop until file found | |
| `babyExperimentBioformats/changeRootDirAllTimelapses.m:41` | uigetdir "Please pick a new shared root folder..." (only if files missing) | | return |
| `babyExperiment/changeRootDirAllTimelapses.m:21-24` | helpdlg then uigetdir | new root folder | return |
| `experiment_processing.m:21` | listdlg "Channels for extraction", multi | all channel names | skip |
| `experiment_processing.m:96` | uigetdir "Please pick a new shared root folder..." | | skip |
| `babyExperiment/loadFrom.m:21` | uigetfile `*.mat` "Name of previously created cExperiment variable" | | return |
| `loadFrom.m:66` | questdlg "change saveFolder" Yes/No/Cancel | "The save folder from which this file was loaded does not match the save location of the cExperiment. Would you like to make them match? (If you have no idea what this means, press 'yes')" | error "User cancelled loading cExperiment" |
| `loadFrom.m:82` | questdlg "Deprecation warning" | old DISCO experiment: save in new location? | error |
| `babyTimelapse/loadFrom.m:13` | uigetfile `*.mat` | | return |
| `copyExperiment.m:10` | uigetdir (starts at saveFolder) | | not checked |
| `selectTPToProcess.m:36` | inputdlg "Tp To Process", 2 fields | start/end TP (current range or 1..N); then `waitbar` "timepoints set for position i of N ..." | error |
| `cropTimepoints.m:10` | inputdlg "Tp to crop?" | first/last to keep (destructive) | error |
| `setChannelOffset.m:26` | inputdlg "ChannelOffsets?" | one field per row of `offset`, "offset channel i : name" (`x y`) | error |
| `setBackgroundCorrection.m:28` | listdlg "channel to correct" | single | return |
| `trackCells.m:22` (exp), `babyTimelapse/trackCells.m:40` | inputdlg "Tracking Threshold" | `5` | error |
| `trackCellsOverlap.m` (exp and timelapse) | same | `0.5` (experiment version) | error |
| `automaticSelectCells.m:51` | inputdlg "Tracklet params", 6 fields | fraction 0.8; frames 5; appear in first X (= last processed tp); present after X (= first processed); max Inf; include daughters "false" | error |
| `makeSegmentationMovie.m:11,15` | uigetdir; inputdlg "position name" | `name` | |
| `guiSetExtractParameters.m:37` | listdlg "What to extract?" single | max, mean, std, sum, basic | error |
| `:65` | listdlg "Which channels to extract?" multi (not for basic) | stores **indices** | |
| `:73-81` | `settingsdlg` "nuclear label?" (only `extractCellDataStandard`): nuclear channel (+"not applicable"), candidate pixels 25, final pixels 5 | **`settingsdlg` missing** | |
| `selectChannelGUI.m` | listdlg helper(name,prompt,multi) | channel names; no callers found | returns ok=0 |
| `exportCurated.m:157` | uigetdir "specify folder in which to export images" | | |
| `OmeroDataset/getValidExpNameGUI.m` | inputdlg "cExperiment name" listing existing names; default next 3-digit number else `001`; empty -> `001`; regex `^[_a-zA-Z0-9]+$` else errordlg "Invalid name. Valid names can only contain letters, numbers and underscores."; if exists questdlg "Replace existing?" Yes/No/Cancel | | returns false |
| `babyExperimentOmero/convertToFolderExperiment.m:14` | uigetdir | | |
| `ImageCache.m:331,360` (babyGUI "Create.../Load...") | uigetdir "Choose folder in which to store local cache..." / "...is stored..."; questdlg "Overwrite existing cache?" default No | writes `ImageCache.txt` with experiment id; load asserts id matches | return |
| `LinkedFile.m:247-345` | questdlg "Update Linked File": Update Base Directory / Update File Name / Cancel; "Add new base dir?" | used for moved cache/preferences files | error |
| `LinkedFile.m:407` | errordlg "There are conflicts in the LinkedFile object, but the UI hasn't been written yet..." | | |
| `AutoSaving.m:44` | uiputfile "Save new Nursery object as..." default `myNursery.mat` | | error |
| `Nursery.m:170,266` | couchDb username inputdlg; confirm-replace (dead/broken) | | |

**Widgets.** `uiFile(parent,filter,filename,relDir,edit=true,maxChar=50|60)` (signature order differs from its docstring): `[label | Change... 60px]`; filter `'/'` = folder; `FileChanged` event. Folder cancel assigns 0 to `fileName` (bug; file branch handles cancel). `uiLinkedFile(parent,link,'filter','*.*','basedir','','Enable','on','maxChar',55,'emptyMessage','<Not yet specified...>')`: `[label | Set 40px]`, shows `<File No Longer Exists>`, event `UserUpdate`. No instantiation found anywhere (grep) - dead code; `set('basedir')` also references undefined `val`. `uiFile` is used by babyCreateGUI and babyGUI ("Save stacks to:").

## 6. Logging, progress, cancel

### 6.1 Wiring
`cExperiment.logger` (transient, lazy `babyLogging(cExp)`) with `shouldLog` synced from `cExp.shouldLog` (default true) on every access. Events: `PositionChanged(index,label,cTimelapse)` from `returnTimelapse`/`createTimelapsePositions`; `LogMsg(message)` from `logmsg(obj,fmt,...)` on experiment or timelapse; `TimepointChanged(tp)`, `TrapChanged(trap)` from static `babyLogging.changeTimepoint/changeTrap`. On position change the logger attaches itself and listeners to that timelapse. `changeTrap` has **no callers**.

### 6.2 Log file
`<saveFolder>/cExperiment_log_.txt` (OMERO: `cExperiment_log_<rootFolder>.txt`, uploaded on success), append mode, follows saveFolder changes, closed after each protocol. Everything written is also echoed to stdout. Timestamps `datestr(now)` = `dd-mmm-yyyy HH:MM:SS`; fields tab separated.

| Event | Text |
|---|---|
| start | `\n\n=====================\n<ts>\tStart <name>...\n` |
| start with args | `...<ts>\tStart <name> using parameters:\n` + `key: value\n`... |
| position | `<ts>\tProcessing position <index> (<dir>)\n` |
| message | `<ts>\t<msg>\n` |
| success | `<ts>\tSuccessfully completed <name> in <t>.\n---------------------\n` |
| cancel | `<ts>\t<name> was cancelled by user after <t>.\n---------------------\n` |
| error | `<ts>\t<name> terminated with an error after <t>.\n---------------------\n` + errordlg "Oh no! There was an error when <name>." (blocking). The exception text is **not** logged |

`<t>`: `%0.0f secs` (<1 min), `%0.1f mins` (<1 h), `%0.1f hours`. Time points and traps are not logged. Args flattened by `flatten_struct` (arrays with a dim >5 -> `<numeric array>`, logical yes/no, struct `{ }` indented, handles as text).

**Protocol names**: "creating new experiment" (args Root folder, Save folder, Pixel size, Image flip, Image rotation, Traps present, Trap template channel), "selecting traps", "tracking traps in time", "baby segmentation", "MM retracking", "tracking cells" (Tracking threshold), "setting extraction parameters" (extractionParameters), "extracting cell information", "compiling cell information", "baby lineage extraction", "auto-selecting any cells in a lineage". (Others may exist in files outside this scope.) Other log messages: trap add/remove, babyGUI edit actions, memory use every 100 time points during segmentation, experiment copy (old and new logs), "Not compiling data N, extraction parameters do not match."

**No Slack, e-mail or other integrations** (grep for "slack" returns nothing). OMERO log upload is the only external side effect.

### 6.3 Progress window
Swing `JFrame` titled with the protocol name, centred; size `484 x (28+30n)`; bars 390x24 stacked at y=30n-27, text `<label>: <value> / <max> | Remain: M:SS`; button **"Cancel..."** at (395,3,80,24). Bars: `Position` (1..npos), `Time point` (1..ntimes = len(timepointsToProcess)), `Trap`. ETA: polynomial fit (deg <=2, lowered if prediction negative) of elapsed vs value; a 1 s timer interpolates and counts down. Command window prints a dot per time point, newline every 60. Not shown when headless (`use_gui`). Other users of `Progress`: ImageCache preload, parseLogFile / compileMetaData ("Compiling meta data..."), babyGUI "Preloading images..." (no custom cancel; closing raises "Terminated by user").

**Cancel**: button sets `cancel=true`; the next `changePos`/`changeTimepoint`/`changeTrap` raises `protocol cancelled by user`, the caller's catch calls `protocol_error` (logs cancel line, no dialog) and rethrows. Granularity = one time point or position; completed positions stay saved, the current one is not. **Closing the window does not cancel**; it only stops updates. Protocols with no time-point events can only be cancelled between positions.

## 7. Workflow steps with NO GUI today (must become GUI actions)

Typical order (from `experiment_processing.m` and method code). "Exp" = `cExperiment`.

| Step | Call and parameters (defaults) | Notes |
|---|---|---|
| Load | `babyExperiment.loadFrom([path, update_savedir 'Yes'/'No', copy_disco])` | babyGUI also loads |
| Select traps | `Exp.identifyTrapsTimelapses(poses=all, trackFirst=ask, clearTrapInfo, trapChannel)` | script: `([],false)` |
| Restrict time points | `Exp.selectTPToProcess(poses, tps)`; destructive: `cropTimepoints(poses)` | |
| Track traps | `Exp.trackTrapsInTime(poses, first=min(tpToProc), last=max, preserve=false, image_reset_time=80, huge_move, image_frac=0.8)`; `first='Timepoints'` lets `last` be a vector | script: `([],[],[],[],200,[150,150])` = reset 200, huge_move [150 150] |
| Channel offset / flat field | `setChannelOffset(poses,offset[nch x 2])`, `setBackgroundCorrection(img,channel,poses)` | |
| Model config | `Exp.babyBrain.map_channel('phase','channel1')`; `Exp.babyBrain.config.<modelset_filter, camera ('mmsCMOS','mmEMCCD'), channel (str or list), zoom ('60x'), nstacks, zstacks, url>`; `Exp.saveExperiment` | **no model-selection UI at all**; default url `http://127.0.0.1:5101/`, version `v0.30.1` |
| Segment + track | `Exp.babySegment(poses=all,'copyconfig',true, 'timepoints',[], 'traps',[], 'showGUI',true, 'keeperrors',false, 'keep_baprobs',false, 'assign_mothers',true, 'refine_outlines',true, 'with_volumes',true, 'verbose',false)` | script passes `'refine_outlines',false`; sets posSegmented, posTracked |
| Retrack (mother machine) | `Exp.mmRetrackCells(poses, timepoints, traps, overwritefirst=false, inverted=false, gr_init=0.02, 'tol',[0.2 2], 'min_area',50, 'max_gr',0.5, 'Nlag',20, 'ythresh',[0 inf], 'phasethresh',[])` | script runs default, then `([],[],[],true,true,0)` |
| Legacy trackers | `Exp.trackCells(poses=segmented, thresh=ask 5)`, `trackCellsOverlap(poses, ask 0.5)` | |
| Select cells | `babyTimelapse.automaticSelectCells(params)`, `Exp.autoSelectLineages(poses=tracked)` | babyGUI only does current trap |
| Set extraction | `Exp.setExtractParameters(poses=all, struct(extractFunction, functionParameters))`; default `@extractCellDataStandardParfor`, type 'max', channels 'all', nuclearMarkerChannel NaN, maxPixOverlap 5, maxAllowedOverlap 25. MM: `@extractCellDataMotherMachine`, `channels` (names), `type 'max'` | |
| Extract | `Exp.extractCellInformation(poses=tracked, doParameterGUI=true, params, cStats)` | script: `(poses,false)`. GUI dialogs only handle Standard/Parfor/ParamsOnly functions; MM passes through silently |
| Lineage / ellipses | `Exp.babyExtractLineage(poses, assign=true, mintps=3, calcEllipse=false)` | script: `(poses,false,[],true)`. `assign=true` needs `baProbs`, i.e. segmentation with `keep_baprobs` |
| Groups | `Exp.chamberMap.<name> = [positions]; Exp.saveExperiment` | Metadata-tab table is an unwired placeholder for this |
| Compile | `Exp.compileCellInformation(poses=tracked, force=false, writelog=true)`; `Exp.compileChambers('cellfilt',fn(cellInf), 'extract','all', 'full_daughters',true, + grData/grsFromCellInf args)` | script: `cellfilt=@(x) sum(x(1).radius>0,2)>4, 'vol_type','length','log_gr',true,'gr_method','slmfixed','mW',15,'dW',15,'birthHandling','cumulative','usefilters',false,'save_D',false` |
| Other grsFromCellInf options | `timepoints, vol_type(conical-corrected default), gr_method(slmfixed), log_gr(false), pixel_size(from Exp), usefilters(true), smallVolThresh 7, smallGrowthThresh 10, joinVolThresh 7, shortTPthresh 5, birthHandling 'none'` | output `<saveFolder>/chamberResults_<name>.h5`: `/args`,`/meta` (JSON as uint16), `/M/<field>`, `/D/<m>/<field>` |
| Export | `exportCurated(Exp,'Folder',f,'Marks','isCurated'\|'all'\|'triplets'\|name,'Channel','brightfield','poses','traps','timepoints','exportFocusStacks',false,'weight',w,'pixel_size',p)` -> `posPPP_trapTTT_tpNNNN_<channel>.png` and `..._segoutlines.png` (tiles in a row, JSON in PNG Description) | |
| Export CSV | `Exp.exportDataToCSV(folder,name_root,struct array(channel,field,name_tail))` | |
| Meta data | `Exp.parseLogFile(logFile,progress)`, `compileMetaData` | |
| Maintenance | `copyExperiment(newdir)`, `changeRootDirAllTimelapses(poses,newroot)`, `clearSegmentationData(poses)`, `deleteAllData(poses)`, `Exp.shouldLog=false`; script's shared-root relocation (lines 74-117) | |

`experiment_processing.m` is run cell by cell and is not a valid linear pipeline: the FRET block (lines 14-17: camera `mmEMCCD`, channels CFP/YFP) overwrites the phase config before the `babySegment` call.

## 8. Defects, dead code, Matlab-only workarounds

| # | Finding | Evidence |
|---|---|---|
| 1 | **Exclusion zones never applied on opening the trap selector**: 4-argument constructor tests `nargin<5`, so zones are always `[]`; no red boxes, no edge exclusion. Only the drift step (position 1) uses them | `cTrapSelectDisplay.m:49,76` |
| 2 | `identifyExcludedTraps` computes indices on the list with pre-existing traps filtered out but applies them to the unfiltered list (wrong traps removed) | `identifyExcludedTraps.m:30-43` |
| 3 | Removing the last trap triggers full automatic re-detection (empty list) | `identifyTrapLocationsSingleTP.m` (`isempty(trapLocations)`) |
| 4 | "Use traps" with no drawn trap: template is constant and channel string is `sprintf` of numeric 1; creation likely errors (inferred) | `initialiseControls.m:160,314` |
| 5 | Empty Date field passes `'date',''`, which the `isrow` validator likely rejects, after the window has closed (inferred) | `:300-308`, `babyExperimentBioformats.m:43` |
| 6 | Invalid pixel size does not abort | `:625-628` |
| 7 | Stacking options not recomputed on add/remove; popup index can go out of range | `:345-385` |
| 8 | Single-time-point data: slider value 0/0 (inferred) | `:529-534` |
| 9 | Nested protocol reset: trap-less creation calls `trackTrapsInTime` inside "creating new experiment", so the outer success line is never logged and cancel flag resets | `createTimelapsePositions.m:131-136`, `babyLogging.m:161-165` |
| 10 | During creation the protocol starts after position 1's change event, so the Position bar/log lag by one position (inferred) | `createTimelapsePositions.m:41-84` |
| 11 | `set.stop_on_error` recurses; `saveobj` uses undefined `this`; log message used as printf format (`%` in text breaks) | `babyLogging.m:145,562,494` |
| 12 | Cancel in many inputdlg/listdlg calls crashes | section 5 |
| 13 | Missing from repo (grep): `experimentInitGUI`, `settingsdlg`, `passcode`, `CouchServer`, `MetaInfo`, `disco_baby_map` (present in the separate `baby-gui-migration` repo), `babyExperimentSamples`, `OmeroDatabase`; GUI Layout Toolbox `uix` and JSONLab `savejson` are external dependencies | |
| 14 | Stubs: Segment/Curate/Extract buttons, Settings tab, Metadata tables, x/y sliders, "...done", time-interval field | section 2.3 |

Need not be ported: Java Swing `Progress`, `prog_terminate*` base-workspace variables, `drawnow` cancel polling, `uiwait/uiresume`, DISCO migration branches (keep only if old files must load), `LinkedFile` UI, `MemAware` memory reporting.

## 9. Interactions

`babyCreateGUI` -> `ImageReaderBioformats` (preview), `babyExperimentBioformats` -> `babyTimelapseBioformats.loadTimelapse` -> `initializeImageProperties`; -> `babyLogging`. `identifyTrapsTimelapses` -> `cTrapSelectDisplay` -> `babyTimelapse.identifyTrapLocationsSingleTP` / `trackTrapsThroughTime`. `babyExperiment.babySegment` -> `babyTimelapse.babySegment` -> `BabyBrain` (HTTP) + `posOverviewGUI`. All long `babyExperiment` methods -> `logger.start_protocol/complete_protocol/protocol_error`.

## 10. Open questions

1. Should the Python app reproduce intended or actual exclusion-zone behaviour (defect 1)? Recommend intended.
2. Are folder / file-series / OMERO sources required in the new creation window? Today they are command-line only.
3. Are the stubbed tabs (Metadata tables, Settings, Segment/Curate/Extract) the intended design to complete?
4. Which extraction functions and legacy trackers must survive?
5. Must existing `.mat` experiments and `cExperiment_log_.txt` format remain compatible?
6. Does `uipanel.Position` in `updateTrapImg` report normalised units (affects template preview fit)? Not verifiable here.

## 11. Porting notes (suggestions)

- Creation window: `QDialog`/`QMainWindow` with `QTabWidget` fixed 300 px left, image view (e.g. pyqtgraph or `QGraphicsView`) right, `QScrollBar`/`QSlider` beneath; keep labels verbatim. A `QRubberBand` replaces `rbbox`, clamped to image bounds.
- Process tab: wire the four existing buttons to Create / Segment / Curate / Extract; add trap selection, trap tracking, time-point range, model selection (call `baby` in-process), chamber groups, compile and export dialogs.
- Trap selection: explicit Accept / Cancel / Previous buttons; write to the model only on accept.
- Run long tasks in a `QThread`/worker with signals for position / time point / trap, a cooperative cancel token checked at the same points (also on window close), and a `QProgressDialog`-style stacked bar with "Cancel..." and remaining time.
- Logging: standard `logging` with a file handler per experiment in the same line format; include tracebacks.
- Unify dialogs in one module; treat every Cancel as a clean abort. A lossless replacement for `experiment_processing.m` should also be a small Python API/script.
