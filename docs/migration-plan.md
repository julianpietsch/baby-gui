# Migration plan: baby-gui to Python/Qt

Target: a standalone desktop app, `baby-gui`, shipped as `baby.gui` in the `baby` repo. It calls BABY in-process,
stores data in HDF5 and runs on PySide6 or PyQt6. References like [05 §8.7] point to `components/`.

## 1. Summary

- **Keep**: the curation window (layouts, labels, shortcuts, colours), the creation window, all edit semantics, and the
  processing steps that today exist only as Matlab commands.
- **Replace**: `.mat` objects -> HDF5; HTTP/`baby-phone` -> direct `BabyCrawler` calls; ImageCache PNGs -> HDF5 cache;
  Java progress windows, GUI Layout Toolbox, SLMtools, splinefit -> Qt/scipy.
- **Main scope surprise**: trap selection, model choice, segmentation, retracking, extraction and export have no GUI
  today ([06 §7]). A standalone app has no command prompt, so it needs a small Process UI for them.
- The Matlab is about 27,500 lines excluding `external/`, much of it duplicated extractors, Omero variants and dead code.

### What was tested for this plan

| Question | Result |
|---|---|
| Do both Qt bindings install beside BABY's `tensorflow<=2.14`, `numpy<2`? | Dependencies resolve on Python 3.9, 3.10, 3.11 (Linux) with pyqtgraph, qtpy, h5py, tifffile. No full install was run |
| Does one code path render on both? | Yes: the same qtpy/pyqtgraph script ran offscreen on PySide6 6.12.1 and PyQt6 6.12.0 (about 17 ms per 2187x729 RGB frame) |
| Are outlines identical in Python? | Cartesian: 300/300 identical. Radial: `draw_radial` differs slightly (2/300 identical); with Matlab's sampling step 300/300 identical ([02 §7]) |
| Can `.mat` class objects be read without Matlab? | `mat-io` 1.0.2 read its own Matlab-written samples (user/handle classes, function handles, Maps, tables; v7 and v7.3). **Not yet tried on a real `cExperiment.mat`** |
| Can `mat-io` live in BABY's environment? | **No**: it needs numpy >= 2.2, BABY needs numpy < 2 |

## 2. Decisions

| # | Question | Decision |
|---|---|---|
| Q1 | OMERO | **Skipped for now.** No extra and no code; phase 7 is deferred |
| Q2 | Reproduce Matlab bugs or fix them? (§9) | **Fix** and document; bug-compatible values are not offered |
| Q3 | Which extraction variants? | **All**, once each, in one engine, including the two that cannot run in Matlab (§6) |
| Q4 | Curation images are displayed upside down (row 1 at the bottom, unlike the creation window; [05 §4.2]) | **Keep** |
| Q5 | Track colours reshuffle at every trap visit | **Stable** colour per label, same `jet` palette, with a "Shuffle track colours" button in the Options tab |
| Q6 | Must old PNG image caches stay readable? | **No**; regenerate |
| Q7 | Real experiments for testing (`.mat` + images), ideally including a DISCO-era and a mother machine one | Available later. Phase 1 can start with synthetic files, but its go/no-go waits for real ones |
| Q8 | File formats | **ND2 added**, through the `nd2` package |

## 3. Dependencies and packaging

```toml
[project.optional-dependencies]
gui        = ["qtpy", "pyqtgraph", "h5py", "tifffile", "nd2"]
pyside6    = ["PySide6"]
pyqt6      = ["PyQt6"]
bioformats = ["bioio-bioformats"]      # brings a JVM; only for other proprietary formats

[project.gui-scripts]
baby-gui = "baby.gui.app:main"
[project.scripts]
baby-gui-convert = "baby.gui.convert.cli:main"   # added in phase 1
```

Install with `pip install "baby-seg[gui,pyside6]"` or `[gui,pyqt6]`.

| Choice | Why |
|---|---|
| **qtpy** | Thin MIT shim; picks the installed binding. Rules: import Qt only through qtpy, use fully scoped enums (PyQt6 requires them), test both in CI. PySide6 is LGPL, PyQt6 is GPL; leaving the choice to the user keeps `baby` MIT |
| **pyqtgraph** | Fast images, the track plot axes and draggable handles in one pure-Python dependency. Set `PYQTGRAPH_QT_LIB` from qtpy's choice before importing it |
| **h5py** | Already installed by TensorFlow |
| **tifffile / imageio** | Image file series, and OME-TIFF and ImageJ stacks without Java. imageio is already a dependency |
| **nd2** | Reads Nikon ND2 files without Java. Actively maintained, BSD-3. Installed and imported beside TensorFlow 2.14 and numpy 1.26; it brings dask. Very old (JPEG2000) files also need its `legacy` extra |
| **bioio-bioformats** (optional) | The only route to full Bio-Formats parity, but needs Java and pulls in xarray/dask, so it stays out of the core. The underlying Bio-Formats library is GPL |
| Not used | napari, zarr, pydantic, an ORM, a plugin system, async frameworks |

Python support for the GUI is **3.10 and 3.11**: TensorFlow 2.14 sets the ceiling and current pyqtgraph the floor.

**Changes needed in `baby` itself** (small, separate commits):
1. Make `baby/__init__.py` lazy (module `__getattr__`). Today `import baby` loads TensorFlow, which would delay every
   launch and is not needed for curation.
2. ~~Add a sampling option to `draw_radial` that matches Matlab.~~ Done in `baby.gui.model.outlines` instead.
3. `ellipse_dims` from `MasterTracker` appears to be pixels *divided* by the model pixel size and is not rescaled
   ([02 §10]). The GUI will compute ellipses from masks, so this does not block the port, but it is worth fixing upstream.

`baby-phone` stays as it is for other clients. The GUI does not use it.

## 4. Architecture

```
python/baby/gui/
  app.py               entry point; start dialog (New / Open / Convert)
  model/               no Qt imports
    experiment.py      Experiment: positions, channels, metadata, marks, groups, config
    transform.py       image transformation settings
    position.py        Position: traps, cells, lineage, selection; dirty flag; per-trap view
    edits.py           every curation edit as a function on a trap ([05 §8])
    outlines.py        knots <-> pixels, morph, resample, interpolate, PCA rectangle
    store.py           HDF5 read/write (section 5)
  images/
    readers.py         ImageReader base class; file series; ND2; TIFF; optional Bio-Formats; stacks of files
    transform.py       flat field, flip, rotate, offset, projection, trap crops ([04 §6])
    cache.py           in-memory + HDF5 trap image cache
  processing/          no Qt imports; each step is a generator yielding progress
    models.py          model-set filtering (from BabyBrain, [02 §3.3])
    segment.py  traps.py  tracking.py  mm_retrack.py
    lineage.py  extract.py  growth.py  export.py
  convert/             mat_to_plain.py (isolated), plain_to_h5.py, export_plain.m (fallback), cli.py
  ui/
    curation.py  strip.py  overview.py  trackplot.py  controls.py
    create.py  traps.py  process.py  progress.py  widgets.py
```

**Principles**
- `model/`, `images/` and `processing/` are usable from a script or notebook, replacing `experiment_processing.m`. The
  UI is a thin layer over them, and the logic is testable without a display.
- One `Experiment` and one `Position` class. The Matlab subclasses per image source become different `ImageReader`s.
- **Conventions**: 0-based indices, `(row, col)` coordinates and BABY's angle convention everywhere, converted once on
  import. Cell labels stay 1-based (0 = none). Exported training files keep their 1-based names and metadata.
- Time is always the raw frame index. Matlab mixes this with an index into processed frames, causing several bugs.
- The active cell is stored as a label, not a list position.

**In-process segmentation**
- `modelsets.get(id)` once per model (kept loaded); one `BabyCrawler` per position; one `crawler.step()` per frame on
  `(traps, rows, cols, z)` in the raw integer type. No transpose or rescaling is needed ([02 §3.4]).
- Long jobs run in one worker `QThread` at a time. Progress arrives by signal, and a cancel flag is checked per frame.
  The next frame is loaded while the current one is processed, as now.
- The curation window is read-only for a position being processed.
- To check early: UI responsiveness while TensorFlow and joblib run in the same process. If it is poor, run the same
  generator in a `multiprocessing` (spawn) process.

## 5. HDF5 format and conversion

### Files

```
<experiment>/
  experiment.h5              config, metadata, marks, groups
  positions/<name>.h5        everything curation edits
  extracted/<name>.h5        extracted time series (regenerable)
  chamberResults_<group>.h5  as today, so baby-fit-grs still works
  cache/<name>/<channel>.h5  optional image cache (regenerable)
  log.txt
```

One file per position mirrors the present design, limits damage from corruption and allows parallel processing.
Position files are small, so each save writes a complete temporary file and swaps it in with `os.replace`; a crash
cannot leave a half-written file. Extracted data is separate so that curation saves stay fast.

### `positions/<name>.h5`

Columnar tables, sorted by (trap, tp), instead of one HDF5 group per cell, which would be slow and large. Values of
variable length are concatenated, with `*_start` columns giving offsets.

| Path | Content |
|---|---|
| attrs | `format`, `version`, `name`, `image_shape`, `trap_shape`, `has_traps` |
| `/traps/centre` | (T, N, 2): row, col; NaN if not tracked |
| `/frames/{processed,to_process}` | bool per frame; frame indices |
| `/cells/{trap,tp,label}` | one row per cell; empty traps have no rows |
| `/cells/{centre,ellipse,cartesian,autogen,modified,focus,volume}` | one row per cell; NaN = missing. `cartesian` is the spline type, which Matlab did not record |
| `/cells/{knot_start,radii,angles}` | knots, in double precision so that outlines are exactly reproducible |
| `/cells/{pixel_cell,pixel_start,pixels}` | outline pixels **only** where they cannot be regenerated exactly from the knots |
| `/original/...` | same layout: outlines before the first manual edit; `/original/frames` includes frames that had no cells |
| `/modified/{trap,tp,time}`, `/errors` | per trap and frame |
| `/lineage/{trap,daughter,mother}`, `/selected/{trap,label}` | replace the sparse matrices |
| `/bud_probs/...` | only if requested at segmentation |
| `/transform` | only if different from that of the experiment |
| `/files` | image file names per frame, for folders of images |
| `/legacy` | unused fields of converted files |

`experiment.h5` holds image source, transform settings, trap templates, channels, positions with status flags, model
config, extraction config, acquisition metadata, times (minutes), groups (`chamberMap`), and marks as `(pos, trap, tp)`
rows using raw frames. Small nested settings are JSON attributes; arrays are datasets. Image paths are stored relative
to one root with a prompt to relocate, replacing three separate Matlab routines.

`version` is checked on open: newer is refused, older is upgraded in memory and written on the next save.

### Converting existing experiments

```
cExperiment.mat + *cTimelapse.mat --(1)--> .mat with plain structs --(2)--> new format + report
```

`baby-gui-convert FOLDER` runs both steps:

1. **`mat_to_plain.py`** replaces Matlab objects by structs. It carries inline script metadata (PEP 723), so `uv run`
   builds its own temporary environment and avoids the numpy conflict. It does not need Matlab, the original classes or
   the `baby-gui-migration` stubs, because it reads class names and properties from the file.
2. **`plain_to_h5.py`**, in BABY's environment, reads that with `scipy.io.loadmat` and maps it to the new format. All
   schema knowledge is here, including DISCO class names and legacy variants ([01 §11]).

The intermediate is an ordinary `.mat`, which is simpler than the raw HDF5 tree first proposed.

**Fallback**: `export_plain.m` writes the same plain structs from Matlab, for use with `baby-gui-convert --plain`, if
`mat-io` cannot read, or is too slow on, real files. **It has not been run in Matlab**: only its handling of structs,
cells and maps was checked, in Octave.

Rules:
- Source files are never modified.
- Outlines are regenerated from knots and compared with the stored mask; any mismatch keeps the stored pixels.
- `ellipse`, `volume` and `bud_probs` whose length disagrees with the labels are dropped and reported, because
  Matlab edits can misalign them.
- `marks` are mapped from processed-frame index to raw frame.
- Nothing is lost silently: unmapped fields go under `/legacy` or are listed in the report, with counts of cells,
  tracks, mothers, edits and marks before and after.
- Extracted data (`extractedData`, `cellInf`) is copied unchanged, except that trap and position indices become 0-based.
- The start dialog's **Convert** button runs both steps when `uv` is available, otherwise it shows the command.

## 6. Feature mapping

| Matlab | Python | Notes |
|---|---|---|
| `babyGUI` | `ui/curation.py` + `model/edits.py` | §7 |
| `babyCreateGUI` | `ui/create.py` | Same tabs; stubs made functional; file series also offered |
| `cTrapSelectDisplay` | `ui/traps.py` | Same clicks; adds Accept/Cancel; warns before discarding cells |
| `posOverviewGUI` | `ui/overview.py`, read-only | Live segmentation view |
| `BabyBrain`, `BabyConfig` | `processing/models.py` + `baby.modelsets` | Model filtering kept; URL and sessions dropped |
| Trap detection, drift tracking | `processing/traps.py` | `match_template`, FFT correlation; Matlab peak-picking rules |
| `trackCellsOverlap`, `...Divide` | `processing/tracking.py` | |
| `mmRetrackCells` | `processing/mm_retrack.py` | Direct port; BABY's `MMTracker` is not equivalent |
| `assignMothers`, auto-selection, lineage extraction | `processing/lineage.py` | |
| `extractCellData*` | `processing/extract.py` | One loop plus a registry of named measures: default, mother machine, params-only, stacks, dilated, peaks and nuclear localisation. See below |
| `grsFromCellInf`, `grData`, `fastGRextraction` | `processing/growth.py` | Below |
| `exportCurated`, `exportStacks`, `save_tiled`, CSV | `processing/export.py` | Uses `baby.io.save_tiled_image`; same filenames and JSON keys |
| `ImageCache` | `images/cache.py` | Raw dtype with display range applied at draw time, so no re-quantisation; byte limit |
| `parseLogFile` | `images/readers.py` | Regexes checked against a real log |
| `babyLogging`, `Progress` | `logging` + `ui/progress.py` | Same log lines, now including tracebacks |

**Growth rates.** SLMtools is replaced by a port of the cubic spline that it fits, with the same equally spaced knots,
regularisation and monotone constraint for daughters, and `sgolay` by `scipy.signal.savgol_filter`. BABY's existing
Gaussian process is offered as a third method. Values agree with SLMtools to rounding error (phase 6 notes). Free-knot
fitting (`slmfree`) is left out unless you use it.

**Extraction variants that cannot run in Matlab.** Both are ported as reconstructions, marked as such in the code, with
tests on synthetic cells because no Matlab reference values can exist.
- `extractCellDataNucLocVariants` uses names that are never defined. They map onto variables that are: `cmask` is
  `cellLoc`, `proj_fl_img` is `trapImage`, `fl_img` is `trapSections`, `nFl` starts as `nCellFL`, `mX`/`mY` are the pixel
  row and column grids, and `cImgDW` in the first depth-wise loop is `zImg`. The Kolmogorov-Smirnov background and
  alpha-radius measures and `nucEstConvDW` can then be computed.
  Its `gaussianLoc*` fields are only ever set to NaN (lines 615-623). Default parameters remain (lines 182-204) but are
  never used, so there is no algorithm to port and the fields are **omitted**, as you agreed. The `ksOpt*` and
  `alphaRadius*` fields are also set to NaN (lines 625-633), but their values are computed just before, in `ks_opt`.
- `nucEstConv3` (here and in `extractCellPeaks`) calls `conv3`, which does not exist, and masks the full image with a
  trap mask. The port uses `scipy.ndimage` on the trap's own sections. The two files normalise differently: by the cell
  mask in the first, by the image boundary in the second. Both are kept under separate names.

**Not ported**, because it cannot run or is never used: `trackCells` and `findMotherIndex` (missing dependency),
`makeSegmentationMovie` (undefined references), `compileCellInformationParamsOnly`, `Nursery`, `AutoSaving`, `LinkedFile`, `uiLinkedFile`, `palette`, `MemAware`.

## 7. User interface

### Curation window
Follow [05 §4-§8] literally: three layouts, 500x370 px control block, Navigate/Options/Annotate tabs, identical label
text, 12 edit modes, the same shortcuts, colours and blending formulas.

| Element | Implementation |
|---|---|
| Image strip | One composed RGB array in a pyqtgraph `ImageItem`; arrows, red contour and handles as items above it that let clicks through |
| Overview | `ImageItem`; click selects the nearest trap |
| Track plot | `PlotItem` with 50/100/200 px heights, moving time line |
| Controls | Standard Qt widgets in fixed proportions |
| Shortcuts | Handled at window level, so they work while a list has focus. Arrow keys and space stay with the focused list or menu |

Deliberate differences:
- The window can be resized. It opens at the size and proportions Matlab would choose.
- Clicks use the exact view transform, not Matlab's 0.6 px offset, and account for zoom only on the zoomed tile.
- Marks are saved on position change as well as on close. In Matlab a crash loses them.
- "Save cTimelapse..." and "Save cExperiment..." keep their positions but read "Save position" and "Save experiment".
- Local cache buttons (Create/Load/Save) stay and use the HDF5 cache.

Not added, to avoid bloat: undo/redo, themes, tooltips, scroll-wheel zoom. The per-trap edit functions make undo cheap
to add later; Matlab has none.

### Creation window and processing
The creation window keeps its layout: tabs on the left (Files, Traps, Metadata, Settings, Process), image preview on
the right. The **Process** tab already has Create, Segment, Curate and Extract buttons, of which only Create works. The
same panel becomes the home of the missing steps, and opens for existing experiments too:

| Button | Opens / does | Replaces |
|---|---|---|
| Create... | validate and save | same |
| Traps... | trap selection per position, drift tracking, time range | `identifyTrapsTimelapses`, `trackTrapsInTime`, `selectTPToProcess` |
| Segment... | model (channel/camera/zoom/z filters), positions, options; live view | `babyBrain.config`, `babySegment` |
| Retrack... | mother machine or overlap, parameters | `mmRetrackCells`, `trackCellsOverlap*` |
| Curate... | curation window | `babyGUI` |
| Extract... | channels, measures, lineage | `setExtractParameters`, `extractCellInformation`, `babyExtractLineage` |
| Export... | groups and growth rates, training images, CSV | `compileChambers`, `exportCurated`, `exportDataToCSV` |

Each is one form with a position list, parameters and Run, built from shared widgets. Rare maintenance commands
(copy, crop time points, clear segmentation, channel offsets, flat field, relocate images) go in the Settings tab.

## 8. Phases

Each phase ends in something usable and tested. Curation comes before processing: it is the largest and most
layout-sensitive part, and converted data lets it be tested against Matlab straight away.

| Phase | Work | Done when |
|---|---|---|
| **0. Groundwork** (code written, see below) | Lazy `import baby`; extras; skeleton; CI on both bindings (offscreen) | `import baby` loads no TensorFlow; empty window opens on both |
| **1. Data and conversion** (code written, see below) | `model/`, `store.py`, outlines, converter, fallback exporter | A real experiment converts with matching counts, and outlines match the Matlab masks. **Go/no-go for `mat-io`**, once real files are available |
| **2. Images** (code written, see below) | File series, ND2, transforms, trap crops, cache; Bio-Formats extra | Trap crops match Matlab output within a stated tolerance |
| **3. Curation** (code written, see below) | Strip, overview, track plot, controls, all edits | Every row of [05 §5, §6, §8] is checked off; side-by-side screenshots reviewed by you |
| **4. Create and traps** (code written, see below) | Creation window, trap selection, drift tracking | New experiment created from images without Matlab |
| **5. Segment and retrack** | Model selection, worker, live view, overlap and mother machine trackers | Same labels and outlines as `baby-phone` on the same images; cancel works |
| **6. Extract and export** | Measures, lineage, growth rates, exports, docs | Training export loads with `baby.io`; `baby-fit-grs` reads the results; README workflow runs start to finish |
| **7. OMERO** (deferred) | Reader, annotations | Agreed operations work against a test server |

**Phase 0 notes.** `baby` now loads `BabyBrain`, `BabyCrawler` and its submodules on first access, which raises its minimum
Python from 3.6 to 3.7. `baby.gui.qt` picks one binding for both qtpy and pyqtgraph: `QT_API` if set, otherwise PySide6
and then PyQt6. Tests pass on both bindings with Python 3.10 and 3.11. Modules from §4
are added when they gain content. `baby`'s own `test_bud_assignment` already failed before this work (the current model
segments 3 cells where the test expects 2), so CI runs only the GUI tests for now.

**Phase 1 notes.** Tests use synthetic experiments, written as Matlab objects by `mat-io` itself in both v7 and v7.3, so
they cannot show that real files will be read: **the go/no-go still needs a real experiment**. Outline drawing matches
the Matlab helpers for 600/600 reference outlines. It is separate from `draw_radial`, so nothing changes in BABY's core.
A position with 72,000 synthetic cells took 36 s and 0.5 GB to convert, then 0.5 s to open. `edits.py` and editing
operations on outlines (morph, resample, interpolate) are left for phase 3, where they are used.

**Phase 2 notes.** Checks made:
- *Transforms and crops* match the original functions run in Octave, to within 1e-10, for flips, rotations of any angle,
  offsets, flat fields, stacks and traps at the image edge. For angles that are not multiples of 90°, Octave's
  `imrotate` stands in for Matlab's. If Matlab gives a slightly different image size, converted positions use the size
  that Matlab saved.
- *ND2 and TIFF* readers give the same pixels, dimensions, channels and times as Bio-Formats, for four public ND2 files
  (up to 24 positions, 5 channels, 3 z) and synthetic TIFFs. **No real ND2 with several time points was available**, so
  that is only tested with an imitation file.
- *Speed* (2048 x 2048, 5 z, 100 traps): 0.18 s per frame from source, 0.46 s if rotated by an odd angle, 6 ms from the
  disk cache. 300 frames of 100 traps use 0.4 GB of memory per channel. The limit is 2 GB by default.

Differences from Matlab:
- Images are cached at 16 bits, not 8. Display limits still come from the frames loaded so far, for each trap.
- Saved images are ignored if the transform or traps have changed since. Matlab kept using them.
- With arbitrary rotations, corners outside the image are filled with the image mean. Some were left at zero.
- When files are stacked, all channels are listed, and one missing from a file is read as zeros. Only channels from the
  last file were listed. Times of later files are known only for ND2; otherwise they are NaN, as before.
- `scaledImSize` uses scikit-image's bicubic resizing, which is close to but not identical with `imresize`. Nothing in
  the Matlab code sets it.
- Left for when they are used: rebuilding the overview from cached traps (phase 3), and choosing a new location for
  images that have moved (phase 4). Missing files raise an error until then.

**Phase 3 notes.** All controls in [05 §5], shortcuts and mouse actions in [05 §6] and edits in [05 §8] are present.
**Your comparison with Matlab is still needed**: layouts have only been checked against the written description, with
synthetic images. Checks made:
- *Interpolated outlines* ("Best guess") match the original `runAutoGen`, run in Octave, for 22 random tracks. Other
  edits are tested for their effects on tracks and lineages, including with random sequences of edits.
- *Window*: 32 tests, most using keys, clicks and drags, pass on both bindings and also at the scale of high resolution
  screens. It has not been tried on a real desktop.
- *Speed* (2048 x 2048, 100 traps, 300 frames): redrawing takes 1 ms for the strip, 80 ms for the overview and 20 ms for
  the plot of a trap with 70 cells. The overview waits until you stop moving through time.

Differences from Matlab, besides those in §7:
- Problems appear in a status bar at the bottom of the window, rather than in the console or a dialog.
- Clicks and drags: small, quick drags work, as does a click where the mouse slips. The handle for rotation is moved if
  it would fall outside of the images. While an outline has handles, clicks elsewhere in its column do nothing, even if that is
  not the current time point; clicks in other columns still morph, as in Matlab.
- "Reverse space bar" is labelled (R), as it needs shift. Track colours are the same on each visit to a trap.
- Breaking or joining an entire track keeps its mother and selection. A track cut part way through is as before.
- A cell cannot be made the daughter of itself or its descendants.
- New cells never take the label of one that was removed, so that the original outline can still be restored.
- The overview and plot are updated after dragging a handle.
- `ImageCache.txt` still identifies a local cache, but the images are in HDF5. Old PNG caches are not read.

Added for this phase: a prompt for the new location of images that have moved, and `baby-gui <folder>`. The main window
had just one button until phase 4.

**Phase 4 notes.** An experiment can be created from images, and its traps selected and tracked, without Matlab. Code is in
`processing/{create,traps,maintain,log}.py` and `ui/{create,traps,maintain,convert,locate,preview}.py`. Checks made:
- *Detection and drift tracking* match the original functions, run in Octave: the prediction image to 1e-9, and every trap
  location exactly, for 6 images and 4 time series (up to 170 frames, with resets, jumps and lost frames). `iqr` and
  `nanmedian` were replaced by equivalents in Octave.
- *Windows*: tests use clicks and drags on both bindings, including the whole workflow from adding files to curation.
  All images were synthetic, and nothing has been tried on a real desktop.
- *Speed* (2048 x 2048): 1 s to find traps, and 0.05 s per frame to track drift besides reading the image.

Known limitation, **kept from Matlab**: detection stops at a maximum below `median - 2 * iqr` of those so far. If traps are
very alike, this can be after only a few of them (for one synthetic image, 5 of 40). The others must be added by clicking.

Differences from Matlab, besides fixing the exclusion zones (§9):
- The window stays open after "Create...", and is then for processing that experiment. "Open experiment..." shows the same
  window. Its image has traps brightened, so drift tracking can be checked by moving through time.
- Existing experiments are never overwritten. The pixel size must be given if the images do not have one; it was 1 before.
- "Time interval" now has an effect: it replaces any times found with the images. It was never read.
- The preview shows images after any stacking. "...done", the x and y sliders, and the tables now work. Labels rename
  channels or positions, and "Add" makes a group from the positions selected in the table.
- Changing the flip or rotation removes the template, which would no longer match.
- "Add folder..." is for a separate file for each image, which needed the command line. Folders for each position are
  described by a template for file names, instead of the search strings of `babyExperiment`.
- Channels only get names with a z section, such as `Brightfield_001`, if there is more than one.
- Trap selection has Accept, Cancel and "Detect again". Accepting traps as they were keeps cells; otherwise it asks before
  removing them. Marks for the position are removed with its cells.
- Tracking: a trap that leaves the image returns to its place if the image drifts back, where it could be displaced after a
  change of reference image. Missing images are skipped. The minimum correlation of 0.05 always applies, not only at first.
- `log.txt` has the same lines as in Matlab, plus tracebacks. Adding and removing each trap is not logged, only the total.
- Maintenance commands are in the Settings tab, which was empty, rather than a menu. Cropping time points keeps their
  numbering: it is an option to remove cells from time points that will not be processed.
- Conversion of Matlab experiments can be started from the main window.

**Phase 5 notes.** Cells can be segmented and tracked from the main window. Code is in
`processing/{models,segment,tracking,mm_retrack}.py` and `ui/{segment,process,progress}.py`. Checks made:
- *Segmentation* matches a live `baby-phone` server on real test images (4 traps, 5 frames, 41 cells): same labels and
  mothers, with outlines within 1.2e-4 pixels.
- *Mother machine tracker* matches the original, run in Octave, for 12 synthetic time series of 30 frames. So do the
  overlap trackers for 6, except from any frame where Matlab gave two cells of a trap the same label (2 of 6 with
  divisions). Here, the later of these cells gets a new label.
- *Windows*: segmentation, its live view, cancelling and tracking again are tested on both bindings.

Differences from Matlab:
- All long tasks, including drift tracking, now run in another thread, so windows can be moved and redrawn meanwhile.
  They are still modal, as edits to an experiment while it is being processed could be lost.
- Model selection, its options and tracking again have windows. These were only available from the command line.
- A position is only replaced once all of its time points are done, so cancelling or an error leaves it as it was.
- Mothers are assigned once, at the last time point. If only some time points are segmented, those cells get new labels.
- The list of models is downloaded as by `baby.modelsets`; without a connection, only models already present are shown.
- `ellipseDims` from BABY are not stored, as their units are inconsistent. Lineage extraction computes them from masks.

**Phase 6 notes.** Cells can be selected, measured and compiled from the main window.

Done: `model/extracted.py`, `processing/{measures,extract,lineage,growth,compile,export}.py`, `ui/extract.py`.

Compared with the original functions, run in Octave on synthetic data (`tests/gui-data/matlab-extracted.npz`):
- Six extraction methods, `assignMothers`, `extractMotherDaughterArea` and `grsFromCellInf` (spline and
  Savitzky-Golay, all three ways to handle births) agree to rounding error, except for the fixes below.
- Octave lacks some functions, so stand-ins were written for `lsqlin`, `savitzkyGolayFilt`, `imgaussfilt`, `medfilt1`,
  `strel` and `fspecial('log')`. The kernel from `imresize` was supplied by the port, so it is **not** independently checked.
- The two reconstructed parts (`nucEstConv3`, Kolmogorov-Smirnov background) have no Matlab values. The second recovers
  the known background and radius of a synthetic nucleus.

Values that differ from Matlab on purpose:

| Field or step | Change |
|---|---|
| `imBackground` | Leaves out the cells of its own trap (section 9) |
| `smallmax5`, with nuclear marker | Convolution was misaligned with the cell |
| `trapBgd*`, mother machine | Measured outside cells, not inside |
| `pillmean`, `pillmedian` | Mask from exact distances to the axis, not `poly2mask`; 1-2% different |
| `split` at births | Includes the last time point |
| `cumulative` at births | Allows for two daughters born together |
| Joined daughters | Three or more parts can be joined; fits stay with the correct daughter |
| Daughter ellipses | The minor axis is saved. Ellipses are always from masks |
| Training exports | Correct `buds` and time points |
| Missing values | NaN, not 0. Coordinates start from 0 in `extracted/`, and from 1 in results and CSV files |
| Positions of unequal length | Padded to the longest, not cut to the shortest |

**Volume.** `grsFromCellInf` uses `conical-corrected` by default, which adds the area to the conical volume. BABY has
included that area itself since February 2021 (`13ed967`), so for anything segmented later it is counted twice. The
default is now `conical`; the other remains for older data.

**Crash with PyQt6.** Garbage collection in the thread of a long task could rarely crash the application while a closed
window was being deleted. This began with phase 5. Only the main thread now collects garbage during such tasks.

Other choices:
- `fastGRextraction` is not a separate function: use "Select...", "Extract..." with "Shape only", then "Compile...".
- Growth rates by `baby-fit-grs --split-at-birth` need all daughters, so compile with "Remove and join daughters" off.
- Assigning mothers again is off by default when extracting, as it would replace edits.
- Flat field images, `maskonly`, the shift between channels and background by experiment are only available from Python,
  as arguments of `extract`.

Phases 4 and 6 can run in parallel with 5. The Matlab repo stays usable throughout.

### Testing
- **Reference data from Matlab** is the main safeguard for trap detection, `mmRetrackCells`, extraction and growth rates.
  A short script for you to run on a small experiment will save inputs and outputs. The outline helpers also run in
  Octave; whether the larger routines do is untested.
- `edits.py`: one test per operation, including effects on earlier/later frames and lineage; random edit sequences must
  keep labels unique per trap and frame.
- `store.py`: save/load round trip, interrupted save, version upgrade.
- UI: a few smoke tests per window on both bindings, driving shortcuts and clicks. Layout is checked by eye.

## 9. Matlab bugs: handling

The first two affect existing results or data, so they matter beyond the port. All five were confirmed in the source.

| Bug | Effect | Port |
|---|---|---|
| Default extractor builds the background mask from a stale loop index (`extractCellDataStandardParfor.m:203-208`) | `imBackground` for **every cell** excludes the cells of the last trap instead of its own | Fix. Values will differ from Matlab |
| `exportCurated.m:334` looks up lineage by the trap's rank within a frame, though it is stored by rank over all exported traps | Wrong `buds` in **BABY training data** when a frame has only some of the marked traps | Fix. **Check past exports made this way** |
| Morph-to-click compares angles without wrapping (`edit_radii_from_point.m`) | May move the wrong knot on BABY outlines, whose angles can be negative | Fix |
| Knot resampling has misplaced operators: `(axmaj+axmin+tan^2)`, should be `(axmaj+axmin*tan^2)` (`InitialiseControls.m:781`) | Knots misplaced on elongated cells: under 1 degree with 8 knots, up to about 23 with 10 | Fix |
| Exclusion zones are never applied when the trap selector opens (`cTrapSelectDisplay.m:49,76`) | No red boxes; edge traps are kept | Fix; zones can be switched off |

Reported by the survey, to confirm when each part is ported: curated Prev/Next order, track row order, copy at the ends
of the series crashing, changing position when trap 1 is empty, daughter ellipse minor axis never set, mother machine
`trapBgd*` measured over cells instead of background, excluded-trap indices. They will be fixed. Full lists:
[01 §13], [02 §10], [03 §13], [04 §10], [05 §11], [06 §8].

## 10. Risks

| Risk | Mitigation |
|---|---|
| `mat-io` fails or is slow on real files | First task of phase 1; Matlab exporter writes the same intermediate |
| `mmRetrackCells` port is subtly wrong (550 lines of index shifting) | Line-by-line port with reference outputs, including intermediate states |
| UI stalls during segmentation | Check at the start of phase 5; process fallback uses the same generator |
| Images look different (rotation, resizing and quantiles vary between libraries) | 90-degree rotations are exact; tolerance tests for the rest |
| Bio-Formats needs Java | Optional extra; most TIFF data will not need it |
| Scope creep | Anything not in a component document needs an explicit decision |

## 11. Licensing

Both repositories are MIT, but baby-gui's notice also credits *Peter Swain, 2014*. Ported code is a derivative, so
add that line to `baby`'s licence. No code from `matlab/external` is carried over.
