# 04. Image I/O, image transformation, ImageCache and OMERO

Porting specification. All paths are relative to `matlab/`. "Verified" means read in code; "inference" marks
statements that rest on Matlab or toolbox semantics that were not executed.

## 1. Purpose and files

| File(s) | Role |
|---|---|
| `ImageReader.m` | Abstract reader interface |
| `@ImageReaderFileSeries/` | Time lapse stored as one image file per (position, channel, z, t) |
| `@ImageReaderBioformats/` | One Bio-Formats file (series = position) |
| `@ImageReaderBioformatsStack/` | Several files (or groups of series) concatenated along T, Z or C |
| `@babyTimelapse/{returnSingleTimepoint,returnSingleTimepointRaw}.m` | Raw load (legacy file list), projection, transformation |
| `@babyTimelapse{FileSeries,Bioformats,Omero}/` | Per-source `returnSingleTimepointRaw`, `loadTimelapse`, reader/dataset handles |
| `@babyTimelapse/applyStandardImageTransformation.m` | Background, rescale, flip, rotation, channel offset |
| `@babyTimelapse/{returnTraps*,returnSingleTrapTimepoint}.m` | Trap cropping |
| `@babyTimelapse/{initializeImageProperties,selectChannelGUI}.m` | Setup prompts; channel picker |
| `@ImageCache/` | In-memory and on-disk cache of per-trap time stacks |
| `@OmeroServer/`, `@OmeroDataset/`, `@babyExperimentOmero/` | OMERO session, pixels, file annotations |
| `+BABYutil/min_max_normalise.m`, `MemAware.m` | Utilities |

External code that is called but is **not in the repo** (verified by grep/find): OMERO.matlab (`loadOmero`,
`omeroKeepAlive`, `getDatasetFileAnnotations`, `getFileAnnotations`, `getObjectAnnotations`,
`getFileAnnotationContent`, `writeFileAnnotation`, `updateFileAnnotation`, `getDatasetTagAnnotations`,
`loadChannels`, `getDatasets`, `getImages`, `getObjectTypes`, `toMatlabList`), bfmatlab (`bfCheckJavaPath`,
`bfGetReader`, `bfGetPlane`), `toJavaList`, `DataHash`, `selectGUIWithWait`.

## 2. State and data structures

### 2.1 Common reader interface (`ImageReader.m:1-22`)

Handle class. 1-based indices everywhere.

| Member | Meaning | FileSeries | Bioformats | BioformatsStack |
|---|---|---|---|---|
| `npos` | number of positions | count of position names | series count | file 1 series count / `PosesPerStack` |
| `posNames` | cell of names | see 3.1 | OME image names | file 1 names (every Nth if grouped) |
| `pos`, `posName` | current position (settable) | rebuilds file map | `setSeries(pos-1)` | stored index |
| `channels` | names at current pos | names present at pos | OME names, else `channel<c>` | see 6 (bug) |
| `nchannels` | | `numel(channels)` | `getSizeC` | `numel(channels)` |
| `imageSize` | 5-vector | **[rows, cols, nZ, nC, nT]** | **[X(width), Y(height), Z, C, T]** | as Bioformats, stacked dim summed |
| `pixelSize` | microns per pixel, or `[]` | constructor option only | OME PhysicalSizeX | file 1 |
| `timeInterval` | interval | unit nominally minutes; NaN if unknown | seconds | file 1 |
| `times` | 1 x nT | nominally minutes; NaN if unknown | seconds | **file 1 only** |
| `meta` | struct | `posNames, channelNames, pixelSize?, posTimes?, posTimeIntervals?` | cache struct `npos, posnames, channels, times` | array/cell of file metas |
| `getTimepoint(T,Z,'C',C)` | returns **(Y, X, Z, C)** | | | |

`getTimepoint` arguments (all three readers): `T` scalar, default 1; `Z` scalar or `[]` (all); `C` scalar, `[]`
(all) or a char that must match exactly one channel by case-insensitive substring
(`@ImageReaderFileSeries/ImageReaderFileSeries.m:415-460`). Note the `imageSize` order differs between FileSeries
and Bioformats (rows,cols vs X,Y); callers only use elements 3 and 5, except `babyCreateGUI` zoom logic which uses
`imageSize(1:2)` of the Bioformats reader as [W,H].

### 2.2 Timelapse-level wrappers

| Class | Persisted properties | Transient |
|---|---|---|
| babyTimelapseFileSeries | `posNum`, `readerArgs` (name/value cell), `timelapseDir` = root folder | `reader` (lazy; `pos=posNum` set on every access) |
| babyTimelapseBioformats | `posNum`, `stackingArgs` struct `{StackAlong, PosesPerStack}`, `timelapseDir` = file path (or cell of paths) | `reader`; `releaseReader()` |
| babyTimelapseOmero | `dataset` (own OmeroDataset copy, `use_omero_cache=true`), `posNum`, `segmentationSource` ('', 'Omero', 'Folder'), `archivedChannelNames`, `fileAnnotation_id`, `flipchannels` (logical per channel) | `server` |

`cellsToPlot = sparse(100,1000)` is initialised by all three constructors (traps x cell labels).
Bioformats reader selection (`@babyTimelapseBioformats/babyTimelapseBioformats.m:65-79`): if `stackingArgs` is a
struct with any non-empty field, use the Stack reader, else the single-file reader.

### 2.3 Channel naming with z suffix

Experiment `channelNames` = `[base1; base2; ...; base1_001..base1_NNN; base2_001..]`:
- Bioformats and FileSeries experiments: **always** add `_%03u` variants for every base channel, even when
  `maxnz==1` (`@babyExperimentBioformats/babyExperimentBioformats.m`, `@babyExperimentFileSeries/...`).
- OMERO: only for channels that have z stacks (`@babyExperimentOmero/babyExperimentOmero.m:99-123`).

Raw load resolution (all three subclasses): exact match of the name against source channels (all z returned);
otherwise parse `^(.*)_(\d{3})$` and return that single z section (1-based; asserts `0<z<=nZ`). More than one
match is an error.

## 3. FileSeries reader

### 3.1 Construction

Options: `ext` (default `{'png','tif','jpg'}`, searched recursively `root/**/*.ext`, case-sensitive on Linux),
`template` (default `'posdir_T_channel_Z'`), `pixelSize` (scalar, um), `timeInterval` (scalar or one per position),
`times` (vector replicated to all positions, or npos x nT matrix; columns must be >= max t).

Each file is reduced to `<relative folder><sep><name without last extension>`; root-level files get a leading
separator. This string is regex-matched **unanchored** (`regexp(...,'once','names')`); non-matching files are
silently dropped (`ImageReaderFileSeries.m:105-153`). No check for "no files matched".

### 3.2 Template to regex

Named templates (`:53-55`):
- `posdir_T_channel_Z` = `<pos>/[^.]*\D<t>_<channel>_<z>`
- `prefixed` = `<pos>{t<t>;c<c>;z<z>}`

Any other string is used as a custom template. A `{a;b;c}` block (max 4 elements, one block only) is expanded to all
permutations joined by `.*`. Then these substitutions are applied in order (`:56-66`):

| Token | Regex (after Matlab escape processing) |
|---|---|
| `*` | `.*` |
| `/` | `[/\\]` |
| `(` / `)` | literal parenthesis |
| `<t>`, `<c>`, `<p>` | `(?<t>\d+)` etc. |
| `<z>` | `(?<z>\d*)` (may be empty) |
| `<pos>` | `(?<pos>[^./\\]+)` |
| `<channel>` | `(?<channel>[^./\\]+)` |

`.` is not escaped, so it is a wildcard in templates. Default template as a Python regex:

```
(?P<pos>[^./\\]+)[/\\][^.]*\D(?P<t>\d+)_(?P<channel>[^./\\]+)_(?P<z>\d*)
```

Consequences for the default:
- A position is a sub-folder name. Root-level files never match (verified from the regex).
- The underscore before z is **mandatory**: `expt_000001_DIC_.png` (no z) and `expt_000001_GFP_003.png` match;
  `expt_000001_GFP.png` does not.
- `channel` may contain underscores; the greedy match backtracks to the last `_`. A non-numeric tail
  (`..._000001_a_b`) gives channel `a` with empty z.
- A folder name containing `.` yields only the part after the last dot as `pos`.
- `prefixed` probably fails at run time: it yields a cell of 6 regexes passed to `regexp` together with a cell of
  file names, which Matlab requires to be equal-sized (inference; not executed).

### 3.3 Inferring positions, channels, z, t (`:155-306`)

- **Zero-indexing:** for each of p, c, z, t independently, if any value is 0 then all values are shifted by +1.
- **Positions:** `<p>` numbers and/or `<pos>` names. Both: must be one-to-one (asserted); names ordered by number.
  Names only: ordered by `unique` (code-point order, so `pos10` < `pos2`, uppercase first). Numbers only: names
  `pos%03d`. Neither: single position `pos001`.
- **Channels:** same rules with `<c>`/`<channel>`; default names `channel%02d`. Channel list is global;
  `channels` for a position is the subset present there, in global order.
- **Z:** missing token or empty capture means 1.
- **T:** missing token means 1.
- **Duplicates** mapping to one (z,c,t): last file silently wins.

`set.pos` (`:336-363`) reads the first file of the position to get (rows, cols) and class, then builds a
(z x c x t) table of file indices. `imageSize(3)` and `(5)` are the **maximum** z and t values at that position;
`(4)` is the number of channels present. `getTimepoint` returns zeros (file class) for missing planes and asserts
indices are within range. RGB files are not supported (3-D `size` breaks `imageSize`).

`times` = `posTimes(pos,:)`, else `timeInterval*(0:nT-1)`, else NaN. `timeInterval` = per-position interval, else
`mean(diff(posTimes(pos,:)))`, else NaN.

### 3.4 FileSeries experiment creation (scripted only; `babyCreateGUI` builds Bioformats experiments)

`babyExperimentFileSeries(rootfolder, savefolder, 'date',..., <reader args>)`: `dirs = reader.posNames`;
`metadata.acqFile = rootfolder`; `metadata.acq.channels = {names, zsect = (maxnz>1)}`, `zsections.sections=maxnz`;
`metadata.posTimes` = `posTimes/60` when times were given (contradicts the "minutes" contract) but not divided on the
interval-only path; `metadata.date` from option, else `\D(yyyy)(mm)(dd)\D` or `\D yyyy\D mm\D dd\D` in the root
path, else input dialog; must contain `\d{4}-\d{2}-\d{2}`.

## 4. Bioformats reader

- Construction: `bfCheckJavaPath`, then `loci.formats.Memoizer(bfGetReader())`, `setId(file)`, metadata store
  (`@ImageReaderBioformats/ImageReaderBioformats.m:32-39`). Memoizer writes a hidden `.bfmemo` file beside the
  source by default (library behaviour, inference). `delete` closes the reader.
- Position = series (`pos-1`). `npos` asserts `getSeriesCount == getImageCount`.
- Channel names: `getChannelName(series,c)`; empty gives `channel1`, `channel2`, ...
- Plane: `idx = getIndex(z-1,c-1,t-1)+1; bfGetPlane(r,idx)`.
- Output class by `getBitsPerPixel`: 8 to uint8; 12/14/16 to uint16; anything else double.
- `pixelSize`: PhysicalSizeX value in the metadata's own unit (assumed um). Y is read but ignored (dead code after
  `return`, `:146-151`). **Bug:** the index passed is the *instrument* index of the image, not the image index
  (`:136-137, 279-286`).
- `timeInterval` (seconds): first present global-metadata key of `dAvgPeriodDiff` (ms), `dPeriod` (ms),
  `Frame Interval` (s); strings parsed; OME Time quantities converted from s/m/h, then /1000 for the ms keys.
  No key: warning and `5*60` s.
- `times` (seconds): `PlaneDeltaT` of plane (z0,c0,t) value (unit assumed s); fallback `timeInterval*(t-1)`.
  Cached per position.
- `instruments`, `rawMetaData` (map of global metadata), `rawReader`, `refresh` also exposed.

### 4.1 Bioformats experiment creation

`babyExperimentBioformats(imgfile, savefolder, 'StackAlong', 'PosesPerStack', 'date')`:
- Stacked if either stacking option is given (defaults `'T'`, 0); all files then form one stacked source. Otherwise
  each file is independent and contributes all its series.
- Pixel sizes must be equal across files. Base channels = `union` over files (sorted). `maxnz` = max Z.
- `dirs` = `pos001..posNNN` (global); `posImgFiles{p}`, `posImgIndices(p)` (series within file);
  `metadata.originalPosNames` = concatenated reader names.
- `metadata.posTimes` (npos x maxT, NaN padded) = `reader.times/60` (minutes).
- `metadata.acqFile = strjoin(files,';')` (used to derive the ID); date rules as in 3.4.

## 5. Stack reader (`@ImageReaderBioformatsStack`)

- Options: `StackAlong` 'T' (default) / 'Z' / 'C'; `PosesPerStack` N (0 = off; if >0 only one file, npos must be a
  multiple of N, and group k = series (k-1)N+1..kN); optional positional `poses` is validated but **never used**.
- Checks equal pixel size, equal position count, and equal X,Y and other non-stacked dims (channel count exempt).
- `imageSize` = that of the first source with the stacked dim summed over sources.
- `getTimepoint`: if the index along the stacked dim is empty, concatenate all sources along dim 3 (Z) or 4 (C);
  otherwise find the source by cumulative size and subtract the offset.
- **Bug** (`:147-163`): the channel union loop overwrites its accumulator, so only the last file's channels are
  returned. `C` is passed to each file as a numeric index, not by name; the comment about zero-filling missing
  channels is not implemented.
- With `StackAlong='T'`, `times` covers only the first file, so `posTimes` is short (NaN padded).

## 6. Image retrieval and the transformation chain

### 6.1 Raw load per source (output (Y,X,Z), 1-based t)

| Source | Steps before the standard chain |
|---|---|
| FileSeries / Bioformats | channel-name resolution (2.3), `reader.getTimepoint(t,'C',c[,'Z',z])`; sets `rawImSize` |
| OMERO | name resolution on dataset channels; non-stacked channel forces z=1; `getHypercube` to (Y,X,Z); if `segmentationSource=='Folder'`: `rot90` then `flipud` (net effect = **transpose** of each plane); if `flipchannels(c)`: `flipud` |
| Base file list (legacy / folder experiments) | see below |

Legacy loader (`@babyTimelapse/returnSingleTimepointRaw.m`):
- `channelNames{c}` is used as an unanchored **regex** on each of `cTimepoint(t).filename`; keep the files with the
  maximum number of matches (>=1); several files form a z stack in list order.
- Unless `timelapseDir=='ignore'` (absolute paths), strips directory parts from stored file names (mutates data) and
  joins with `timelapseDir`.
- Missing file: dialog with 5 s wait ("select new location" / "retry"), then folder picker; repeats. In `'ignore'`
  mode it errors.
- Files ending in upper-case `TIF` are read with page index `i` = stack index (quirk).
- No matching file: returns zeros of `rawImSize` (double) and prints a notice.

OMERO `flipchannels` test is `length(flipchannels) > channel`, so the last listed channel is never flipped
(off-by-one; repeated in `returnSparseTrapTPs` and the extraction functions).
Unknown OMERO channel: `zeros(ds.imageSize(1:3,'uint16'))` is invalid and errors.
FileSeries: `if isempty(channel) || nargin<3` errors when channel is omitted; an unknown channel name silently
gives `C=[]`, i.e. **all** channels (4-D output). The same silent behaviour applies to Bioformats.

### 6.2 `returnSingleTimepoint(tp, channel=1, type='max')`

1. If `temporaryImageStorage.channel == channel`, return `double(temporaryImageStorage.images(:,:,tp))`
   immediately (no projection, no transforms).
2. Raw load, cast to double.
3. Z projection along dim 3: `max` (default), `min`, `sum`, `stack` (none). Unknown type behaves as `stack`.
4. `applyStandardImageTransformation`.

No mean projection and no normalisation occur here.

### 6.3 `applyStandardImageTransformation(img, channel)`: exact order

`m = mean(img(:))` is computed first, from the **pre-correction** image, and is the pad value in steps 4 and 5.

1. **Background (flat field) correction**, if `BackgroundCorrection{channel}` non-empty (matrix F at raw size,
   replicated over z): with scalar `BackgroundOffset{channel}` = o, `img = o + (img - o).*F`; else `img = img.*F`.
2. **Rescale**, only if `scaledImSize ~= rawImSize`: `imresize(img, scaledImSize)` (Matlab default: bicubic with
   antialiasing). Nothing in the repo sets `scaledImSize` to differ (it is set to `rawImSize` at init, or to
   `imSize` on load of old objects, `babyTimelapse.m:455-456`). Broken for stacks (assigns a 3-D result into one
   slice, `:31`).
3. **Vertical flip** if `image_flipud` (reverse rows).
4. **Rotation** if `image_rotation ~= 0`, per z slice: `b = ceil(0.5*max(scaledImSize))`; pad all sides by b with m;
   `imrotate(angle, 'bilinear', 'loose')` (angle in degrees, **positive = counter-clockwise** on screen); crop b
   pixels from every side of the result. For multiples of 90 the output is exactly the rotated image (H and W swap
   for 90/270). For other angles the output is larger than the input.
5. **Channel offset**, if row `offset(channel,:) = [dx, dy]` non-zero: pad by (|dy|,|dx|) with m and crop so that
   `out(y,x) = in(y+dy, x+dx)`, out-of-image pixels = m, size unchanged (`:60-65`).
6. If `imSize` empty, set it to output [rows, cols].

There is no crop step other than trap extraction, and no cropping of the field of view.

### 6.4 Trap extraction

`returnTrapsTimepoint(traps=all, tp=1, channel=1, type='max')`:
- If `trapsPresent`: image = step 6.2; pad by `bb = max(bb_width,bb_height)+100` with **1.2*mean(image)** (the doc
  comment says mean); for each trap `x=round(xcenter)+bb`, `y=round(ycenter)+bb` (1-based, x=column, y=row) crop
  `(2*bb_height+1) x (2*bb_width+1)`. Output (H,W,nTraps), double.
- Else return the whole transformed image.
- `type='stack'` keeps only the first z slice for trapped data.

`returnSingleTrapTimepoint` is a thin wrapper (empty type means max).

`returnTrapsFromImage(image, tp, traps=all, padding_value)`: default pad 0 for logical, else mean. If
`size(image,1)==2*bb_height+1` the input is a horizontal strip of tiles (takes the first `numel(traps)` tiles, not
indices `traps`); else if size equals `imSize`, crop by trap location as above; else error. Without traps returns the
input. Output double.

`returnTrapsTimelapse(traps, channel=1)`: (H,W,nT,nTraps) over all timepoints. No callers (dead).
`selectChannelGUI(name, prompt, multiple=false)`: `listdlg` over `channelNames`, returns `(indices, ok)`. No callers.

### 6.5 `loadTimelapse` and `initializeImageProperties`

Subclass `loadTimelapse` (`'TimepointsToProcess'` default all; FileSeries/Bioformats also `'PixelSize'`, falling
back to `reader.pixelSize`): create one empty `cTimepoint` per source t (`trapLocations=[]`),
`timepointsProcessed = false(1,nT)`, load raw image of the first processed t, channel 1, then call
`initializeImageProperties` with remaining args. OMERO version does not take or derive a pixel size.

`initializeImageProperties(image, ...)` options: `PixelSize`, `ImageRotation`, `FlipImage` (default false),
`TrapTemplate` (matrix, or struct with `positiveExamples`/`negativeExamples`), `TrapTemplateChannel` (index or
name), `TrapsPresent`. Missing values are prompted while showing the image (autoscaled):

| Missing | Prompt | Default |
|---|---|---|
| TrapsPresent (and no template) | "Are traps present in this Timelapse?" Yes/No | Yes |
| ImageRotation (only if traps; else 0) | "Enter the rotation (in degrees counter-clockwise) required to orient opening of traps to the left" | 0 |
| PixelSize | "...size of the pixels in this image in micrometers (... 60x ... 0.182 micrometers)" | 0.182 |

Sets `rawImSize = scaledImSize = size(image(:,:,1))`, then `imSize = size(transform(image, trapTemplateChannel|1))`.
A template implies traps present.

## 7. ImageCache

### 7.1 What is cached

`imcache{ipos, ichannel}{itrap}` = array `(trapH, trapW, nT_cached)`, class `storage_class`. Companions:
`imrange{ipos,ichannel}{itrap} = [min,max]` raw range (init `[Inf,-Inf]`), `loadedtps{...}{itrap}` logical nT vector.
Maps: `posMap` (experiment pos to ipos), `channelMap` (name to ichannel, shared by all positions),
`trapMaps{ipos}` (trap index to itrap). Content is the **max z projection** after the full transformation chain,
cropped per trap. It is not the whole field (`@ImageCache/ImageCache.m:845-879`).

`timepointIndices{pos}` = indices of processed timepoints (if any) else `timepointsToProcess`. **All cache time
indices are indices into this list**, not raw frame numbers. Trap count must be identical at all these timepoints.
Stack size: `(2*bb_height+1, 2*bb_width+1, nT)`, or `(imSize(1), imSize(2), nT)` without traps (`:143-196`).

### 7.2 Normalisation and bit depth

- `storage_class` is effectively always `uint8`: the constructor parses `storage_class` and `storage_model` but never
  applies them (`:76-86`); the `storage_model` setter writes to `storage_class_val` (`:740`). `storage_model`
  ('bytrap') is unused.
- `imnorm(x,lo,hi) = uint8(255*(x-lo)/(hi-lo))` (round and saturate); `imraw(v,lo,hi) = lo + (v/255)*(hi-lo)`.
  A constant image gives 0/0, which casts to 0.
- Range is per (position, channel, trap) and grows with each newly loaded timepoint. When it grows, previously loaded
  frames are de-quantised and re-quantised to the new range (cumulative rounding loss) (`:860-877`).
- Return classes: `double` (default) = `v/255` in [0,1] relative to the trap's current range; `raw` = `imraw`;
  `uint8` = stored; `uint16` = `imraw` then re-normalised to 65535 with the same range.

### 7.3 Public API

| Method | Behaviour | GUI caller |
|---|---|---|
| `ImageCache(cExperiment,'LocalCachePath',p)` | create; optionally open disk cache | `babyGUI.m:233-240` |
| `loadTimelapse(pos, preloaded)` | make `pos` current (reuses caller's cTimelapse) | `babyGUI.m:532` |
| `addPos(pos)` | register position, traps, sizes; fires `InfoUpdated` | `babyGUI.m:259,533` |
| `addPosChannel(pos, ch or list)` | register channels (error if absent in timelapse) | `babyGUI.m:261` |
| `getTrapTimepoints(pos,trap,ch,tps,class='double',unprocessed=false)` | (H,W,numel(tps)); `pos=[]` = current | `refreshTrapIms.m:13`, auto-normalise |
| `getTimepointTraps(pos,tp,ch,traps=all,class,unprocessed)` | (H,W,nTraps) | `refreshPosImage.m:12` (`'raw'`) |
| `loadPosChannel(pos,ch,tps=all,progress)` | preload all traps | "Preload..." button |
| `clearcache()` | drop all image memory (next init rebuilds ranges and flags) | "Clear..." button |
| `cachesize()` | `prod(stackSize)*bitsPerPixel*sum(trap cells)`, i.e. **bits**, using current stack size | GUI shows `round(bits/8/1e6)` MB |
| `createLocalCache(path?)` / `openLocalCache(path?)` | set disk cache folder | "Create..." / "Load..." |
| `saveLocal(poses=all,channels=all,progress)` | write PNG tiles | "Save..." passes current pos and channels |
| `saveLocalPosChannel`, `saveLocalTrapStack`, `loadLocalTrapStack`, `loadTimepoint` | lower level (`loadTimepoint` has no callers) | |
| `savedir`, `stackSize`, `posNames`, `channels` | properties | |

There is **no memory limit, no eviction, no prefetch and no parallelism**. Loading is synchronous, one timepoint at
a time (one full-frame load yields all traps). "Preload" is the only look-ahead. Invalidation is only `clearcache`
(or a stack-size mismatch in `init_cache`): changes to rotation, flip, offset, background or trap locations do
**not** invalidate memory or disk entries.

Load order on miss: in memory, then disk PNG (errors `NotSaved`/`BadImage` are swallowed), then source.

### 7.4 On-disk format

```
<cachepath>/ImageCache.txt                 one line: cExperiment.id (must match on open)
<cachepath>/<cExperiment.dirs{pos}>/trap_%03u_%s.png     (trap index, channel name)
```
- 8-bit greyscale PNG (cache `storage_class`), one per trap per channel, all cached timepoints tiled.
- With n frames: `p = ceil(sqrt(n))`, `r = floor(n/p) + (mod(n,p)>0)`. PNG size is `(p*H) rows x (r*W) cols`.
  Frame k (0-based) sits at row block `k mod p`, column block `floor(k/p)`, i.e. filled **down** first (`:433-457`).
- PNG text chunk `Description` (also the metadata):
  `n_tiles: %u; tile_array: %ux%u; image_dim: %ux%u; range: [%.1f,%.1f]; exptID: %s; posID: %u; trapID: %u; channel: %s`
  where `tile_array` = `p x r`, `image_dim` = `H x W`, `range` = raw min/max (1 decimal; exponent/Inf not parseable).
- Load validates exptID, posID, trapID, channel and dimensions, replaces the trap's cache and range, marks all
  timepoints loaded. For OMERO experiments a missing `..._3` channel is retried as `..._003`.
- Channels `segoutline`/`segarea` are saved instead as indexed PNG label images (pixel = cell label, filled for
  `segarea`), colormap black + `jet(maxLabel)`, index 0 transparent. Nothing loads them, and the GUI never requests
  them.
- `createLocalCache` only writes the marker (with overwrite confirmation) and records the folder; it saves no images.
  The folder is held as a `BABYutil.LinkedFile` (relocatable, may prompt the user; cancel disables for the session).
- Persisted with the experiment: only `savedir_val`, `storage_class_val`, `storage_model_val`
  (`babyExperiment.imcache_val`); all image data is transient.
- `saveLocal` calls `clearcache` after each position, wiping the in-memory cache.

### 7.5 Display normalisation downstream (needed to reproduce appearance)

- Trap tiles (`@babyGUI/refreshTrapIms.m`): `x = cache double`; if a manual range `[a,b]` exists for the channel,
  `x = clip((x-a)/(b-a),0,1)`; multiply by `alphascale`.
- Auto-normalise (`@babyGUI/InitialiseControls.m:920-940`): q = quantiles [0.0001, 0.9999] of the current
  trap/timepoint in cache units; `[a,b] = q(1) + ([0 1]-0.0001)*(q(2)-q(1))/0.9998`. Because cache units move when
  the trap range grows, a stored range can drift.
- Overview (`@babyGUI/refreshPosImage.m`): whole frame from cache (`'raw'`, reassembled with
  `returnWholeTrapImage`, quantiles over non-zero pixels) or from source (`returnSingleTimepoint` max), clip to
  quantiles [0.0001, 0.9999], times `alphascale`; non-trap areas x0.7; current trap has a 3 px yellow-tinted
  outline (R,G = `0.4+0.6*v/0.7`, B unchanged). Cached overview is default only if a disk cache exists, the
  experiment is not OMERO and the source file is missing (`babyGUI.m:275-286`).
- `posOverviewGUI` keeps its own uint8 full-frame cache with the same quantile clip.

### 7.6 Utilities

- `min_max_normalise(x)`: `x-min(x(:))`, divide by max if >0.
- `MemAware.getMemUsage`: sums `whos` bytes of copyable properties and formats B/KB/MB/GB (Matlab introspection,
  need not be ported).

## 8. OMERO

### 8.1 Connection and credentials

- `Nursery.setOmeroConfig(url,user,password,port)` stores them; the Nursery is an auto-saved `.mat` preferences
  file, so the **password is stored in plain text** (`Nursery.m:20-23, 243-250`). `Nursery.omerodb()` creates and
  caches one `OmeroServer` (port default 4064).
- `login`: reuse if `getConfigService` works; else close old client/timer, `omero.client(url,port)`,
  `createSession(user,pwd)`, start keep-alive timer. `delete`/`logout` close the session. `ensure_session` =
  `keepAlive`, falling back to `login`.
- Local folders: `cachePath` = `~/Documents/OmeroTemp` (mac/Linux) or `C:\Users\<user>\OmeroTemp`;
  `downloadPath` = `cachePath/tmp`. **Nothing creates `OmeroTemp`**; download functions error if it is missing.
- `cleartmp` (at construction) empties `tmp` and every `dataset_<id>` folder whose `Nursery.localOmeroCache` row has
  `cExperiment=false`. `downloadDir(ds)` returns `cachePath/dataset_<id>` (new rows default `cExperiment=true,
  rawimages=false, previewimages=false`) or `tmp`.

### 8.2 Dataset listing and tags

| Function | Behaviour | omero-py equivalent (suggestion) |
|---|---|---|
| `getDsListFromTag(text)` | all tag annotations on datasets; case-insensitive substring on tag text; HQL query for datasets linked to those tag ids; returns (datasets, names) | `conn.getObjects("TagAnnotation")`, `conn.getObjectsByAnnotations("Dataset", ids)` |
| `OmeroDataset(idOrTagTextOrObject, meta, meta_only=true, use_omero_cache=false)` | string must match exactly one dataset | `conn.getObject("Dataset", id)` |
| `omero_tags` | struct array `{id, description, name}` | `ds.listAnnotations()` filtered to tags |
| `filenames`, `cExperiments` | names of dataset file annotations; experiments match `^cExperiment_(.*)\.mat$` | `ds.listAnnotations()`, `FileAnnotationWrapper.getFileName()` |
| `listcExperiments(ds)` | `(suffixes, fileAnnotations)`; tag string takes first dataset | |
| `images` / `posNames` | images keyed by sanitised name (leading `_` or digit gets `x_` prefix) | `ds.listChildren()` |

`posNames` source: log `logPosNames`, else acq `positions.name`, else image names; if any image is missing from the
list, image names are used; finally `intersect` with image names, so order is **sorted**
(`OmeroDataset.m:426-464`). `pos` defaults to the first; `posNum` indexes `posNames`.

### 8.3 Dataset metadata

`parseMeta` yields `{dsId, name, cExperiments, logfiledata, acqfiledata, multiplelogfiles?, multipleacqfiles?}` from
the attachments matching `log\.txt$` and `Acq\.txt$` (first of each); `'missing'` / `'parse_error'` on failure.
`use_omero_cache` keeps downloads in the dataset folder, otherwise they go to `tmp` and are deleted.

**Unresolved:** it calls free functions `parseLogFile(file, meta_only)` and `parseAcqFile(file)` (`:123, :145`)
that do not exist: only the method `@babyExperiment/parseLogFile.m` and a local function `parseAcqFile` inside it.
As the repo stands both give `'parse_error'`, so only image names and pixel-based inference work. The formats to
implement are in that method (header lines `Microscope name is:`, `Acquisition settings are saved in:`,
`Omero tags:` etc.; `^------Time point_N-`, `^Position:N,name`, `^Channel:X set at:dd-mmm-yyyy HH:MM:SS`,
`^Exposure time:Nms`; Acq sections `Channels:`, `Z_sectioning:`, `Time_settings:`, `Points:`, `Flow_control:`).

`id` = `parseAcqFileIntoID(logfiledata.acqFile)` giving `<user>_<mic>_<yyyy>_<month>_<dd>_<name>`
(`babyExperiment.m:334-359`); pre-2015-05-05 paths lacking the mic ID get `Batman`.

Channel names per position (`:514-572`), first available: (1) OMERO logical channel name; (2) c-th log exposure-time
field with exposure >0 at that position; (3) c-th acq channel not disabled by the positions table.
`hasZstacks`: acq channels table `zsect` if all names listed (returned in *table* order); else nZ<=1 gives false;
else read z 2..end at three timepoints (step `floor((nT-1)/2)`, fails for nT<3) and mark channels with non-zero sum.

### 8.4 Pixel download

`getHypercube(hsize, offset, step, 'X','Y','Z','C','T', 'pixelstore')`: vectors in **XYZCT**, 1-based in Matlab, sent
0-based; per-axis option is `start`, `[start stop]` or `[start stop step]`. Uses
`RawPixelsStore.getHypercube(offset, size, step)`; bytes are big-endian (handled by the double `flip` +
`typecast`); result permuted to **(Y,X,Z,C,T)** in the pixel type (`:157-248`).
Python (suggestion): `conn.c.sf.createRawPixelsStore()` / gateway `image.getPrimaryPixels().getPlanes()/getTiles()`,
`np.frombuffer(..., dtype='>u2')`.

`getSampleImages(nsamples,...)`: per-channel sample stacks; no callers (dead).

`returnSparseTrapTPs(cTimelapse, traps, tps, channel)` (used by `exportCurated.m:273`): reads only the tiles for
(trap,tp) pairs, output (H,W,Z,N). Maps trap centres back to raw coordinates (undo rotation about
`(imSize+1)/2`, undo flipchannels / Folder transpose about raw centre), requires rotation multiple of 90, pads
out-of-bounds with the median, re-applies transforms with `rot90`. Ignores channel offset, background correction and
`image_flipud`. **Broken:** uses `this.database.Session` (property is `session`).

### 8.5 Attachments: download and upload

`downloadFile(dataset, names|[]|annotations, targetFolder)` returns `(path(s), annotation(s), updated)`:
skip download when local SHA-1 equals the OriginalFile hash; duplicates by name take the first.
`updateFile(dataset, paths, 'dsFiles', fas, 'Description', d, 'Dummy', false)`: match by **file name**; new file:
`writeFileAnnotation` + `DatasetAnnotationLinkI`; existing: replace content only if SHA-1 differs (description not
updated). `Dummy` creates an empty placeholder annotation to reserve an id before the object is serialised (any
existing local file is moved aside and restored).
`deleteFileAnnotations` issues `Delete2` per annotation (broken: `obj.Session`; no callers).
omero-py (suggestion): `conn.createFileAnnfromLocalFile`, `dataset.linkAnnotation`, `fileAnn.getFileInChunks()`,
`conn.deleteObjects("Annotation", ids)`; in-place replacement needs `RawFileStore` on the existing OriginalFile
(verify).

Attachment names:

| File | Content |
|---|---|
| `cExperiment_<suffix>.mat` | experiment (`rootFolder` = suffix) |
| `<posName>cTimelapse_<suffix>.mat` | one per position |
| experiment log file (`logger.file_name`) | log |

### 8.6 Experiment operations

- **New** (`babyExperimentOmero(dataset, expName='001')`): `saveFolder = downloadDir(dataset)`, `dirs = posNames`,
  channel list per 2.3, `metadata` = dataset meta with log fields hoisted and `acqfiledata` renamed `acq`, logging on.
- `getValidExpNameGUI`: lists existing names; default next 3-digit number else `001`; allows `^[_a-zA-Z0-9]+$`;
  duplicate asks replace Yes/No/Cancel.
- `createTimelapsePositions(searchString(ignored), poses, ...)`: per position build `babyTimelapseOmero`, set
  metadata, `loadTimelapse`, copy pixelSize/rotation/trapsPresent/templates/timepoints from the first (warn on
  differences), save each, save experiment; without traps run `trackTrapsInTime`.
- `saveExperiment`: ensure both annotation ids (dummy upload), save with `cTimelapse` detached, upload experiment and
  log. `saveTimelapseExperiment(pos, saveCE=true)`: same for one position (asserts dataset pos matches).
- `returnTimelapse(n)`: download `<pos>cTimelapse_<suffix>.mat` (SHA-1 cached), load, override `channelNames` and
  `metadata`, attach `imcache`. Includes an optional legacy DISCO conversion needing external `disco_baby_map`.
- `loadcExperiment(dataset, suffixOrAnnotation)`: download experiment and log, set `saveFolder` locally.
- `copyExperiment(newSuffix, delete_extracted=false)`: clear annotation ids, resave all files under the new suffix
  (optionally dropping `extractedData`/`cellInf`).
- `convertToFolderExperiment(saveFolder)`: copy into a plain `babyExperiment` (excluding `rootFolder`,
  `saveFolder`; `defaultExtractParameters` for timelapses), copy log, save all.
- `OmeroServer.createExperimentFromDs(ds, expName, pixelSize, trapChannel, useTraps, rotation)`: resolve, ask name,
  create, `segmentationSource='Omero'`, create positions, save.

## 9. Interactions

- `babyCreateGUI` uses `ImageReaderBioformats` for file selection/preview (channel default: name containing `field`,
  `phase`, `dic`, `tl`), then `babyExperimentBioformats(...).createTimelapsePositions` with rotation in multiples of
  90, flip, pixel size, trap template and channel `name_%03u`.
- `babyExperiment.createTimelapsePositions` calls `newTimelapse(pos)` then `loadTimelapse`; args from the first
  position are reused for the rest (prompting once).
- Consumers of `returnSingleTimepoint`/`returnTrapsFromImage`: segmentation, data extraction, trap detection and
  tracking, `exportStacks`, `exportCurated`, `posOverviewGUI`, `cTrapSelectDisplay`.
- `babyExperiment.imcache` getter re-binds the cache to the experiment; `returnTimelapse` passes it on.

## 10. Defects, dead code, Matlab-only workarounds

Additional to those noted inline:
- `ImageCache.init_cache` errors if rows and columns of `imcache` both need to grow at once (stale `cachesize(1)`
  for the new columns, `:785-798`).
- `getTimepointTraps`: inside the disk-load loop `areloaded` is overwritten with a scalar per trap, so a failure for
  an earlier trap is masked by a later success and returns zeros (`:70-88`).
- `timepoints_are_unprocessed` paths compare against the cell array `timepointIndices` (error). No callers.
- `addPos` early-returns without making `pos` current; callers must call `loadTimelapse` (they do).
- OMERO creation looks broken (inference from parser rules): `babyExperimentOmero.createTimelapsePositions` calls
  `loadTimelapse('',loadargs{:})` (`createTimelapsePositions.m:57`) while the OMERO `loadTimelapse` accepts only
  name/value pairs; `createExperimentFromDs` passes the old positional signature (`'all'` as poses).
- `@babyTimelapseOmero/saveTimelapse.m` references undefined `cExperiment` (dead).
- `babyGUI` title, `parseLogFile` and `exportCurated` use `cExperiment.omeroDs` / `OmeroDatabase`, which are not
  properties of `babyExperimentOmero` (it has `dataset`, `server`).
- FileSeries experiment: `maxnz` loop never changes `reader.pos`; `padarray(x, n, NaN)` pads rows, not the end of the
  time vector, when positions have different lengths.
- `babyExperimentOmero` constructor tests `nargin<3` for a 2-argument function (harmless).
- Matlab-only, do not port: Java progress windows, Java type conversions, byte-order double flip, hypercube z-step
  search in `getSampleImages`, `MemAware`, `Nursery` table of cache flags (replace with a config), Memoizer handling.

## 11. Open questions

1. Where are the log/acq parsers expected by `OmeroDataset` (another repo on the Matlab path?).
2. Is OMERO still used? Which of creation, loading, export is required? Existing data may depend on the
   `segmentationSource='Folder'` transpose and `flipchannels`.
3. Should time units be normalised (recommend seconds in readers or minutes everywhere, chosen once)?
4. Should existing on-disk PNG caches be readable by the new app, or regenerated?
5. Are `scaledImSize` rescaling, non-90-degree rotation, channel `offset` and `BackgroundCorrection` used by real
   data?
6. Is matching Matlab's `flipchannels` off-by-one required for reproducing existing results?

## 12. Porting notes (suggestions only)

Keep one `ImageReader` protocol returning `(Y,X,Z,C)` numpy arrays, `image_size` as a named tuple, 0-based internally
with conversion at import of legacy data (trap centres, timepoint and z indices are 1-based).

| Need | Candidate | Trade-off |
|---|---|---|
| PNG/TIFF file series | `tifffile` + `imageio`/Pillow | small, fast; you keep the template regex logic |
| OME-TIFF | `tifffile` | no Java; metadata via `ome-types` |
| ND2 | `nd2` | native, exposes per-frame times; ND2 only (the `dPeriod` keys suggest ND2 input, inference) |
| Many formats | `bioio` + plugins (successor to `aicsimageio`) | one API, lazy dask; plugin and dependency weight |
| Full Bio-Formats parity | `bioio-bioformats` / `python-bioformats` via `scyjava` | needs a JVM; slow start |
| CZI | `aicspylibczi` / `bioio-czi` | check licences |
| OMERO | `omero-py` (`BlitzGateway`) | needs ZeroC Ice; make it an optional extra |
| Credentials | `keyring` or prompt | do not persist plain text |

- Flip/rot90: numpy. Arbitrary rotation: `skimage.transform.rotate` / `scipy.ndimage.rotate(order=1)`; reproduce
  the pad-with-mean and symmetric crop, and test output size against Matlab. `imresize` bicubic antialiasing is not
  identical in any library.
- Cache: `dict[(pos, channel, trap)] -> ndarray` with an LRU byte limit and a `QThreadPool` prefetch is a modest
  improvement. Storing uint16 (or raw) with display ranges computed at render time avoids re-quantisation; keep
  per-trap min/max behaviour so the display matches.
- Disk cache: an HDF5 dataset per (pos, channel) with range and experiment ID attributes (consistent with the h5py
  serialisation plan); add a hash of the transform parameters for invalidation; optional importer for the PNG tiles.
- Replace `.mat` OMERO attachments with the new HDF5 files under equivalent names; keep SHA-1 skip logic.
