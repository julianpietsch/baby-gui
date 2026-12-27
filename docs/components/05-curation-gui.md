# 05 - Curation GUI (`babyGUI`)

Port specification for the MATLAB curation GUI. Paths are relative to the repo root; `GUI/` = `matlab/@babyGUI/`,
`IC` = `GUI/InitialiseControls.m`, `UW` = `GUI/UpdateWindowElements.m`, `ET` = `GUI/EditTracking.m`.
"Inference" marks statements not provable from the code alone. Bug numbers (B1...) refer to section 11.

## 1. Purpose and files

Manual curation of cell outlines, tracks, mother/daughter assignments, cell selection, focus stack and
per-(trap, timepoint) curation marks of a `babyExperiment`, one position at a time. Launched as
`babyGUI(cExperiment?, pos=1, 'ImageCache',[], 'TilesContext',2, 'Channels',{}, 'CachedOverview',[])`
(`GUI/babyGUI.m:208-219`). With no experiment a load dialog opens (`babyExperiment.loadFrom`); cancel exits.
Callers: `matlab/experiment_processing.m:46,69` (and interactive use, README).

| File | Content |
|---|---|
| `GUI/babyGUI.m` | class, state, setters, colours, marks, cached areas, save/close |
| `IC` | control panel, all GUI callbacks, keyboard, mouse hookup, copy/reset/nknots/jump/focus/norm/export |
| `UW` | window geometry per layout, axes/slider creation, background image |
| `ET` | click handling: every outline/track/lineage/selection/focus edit, interpolation |
| `GUI/updateDraggable.m`, `removeDraggable.m` | draggable knot editing (`removeDraggable` deletes all handles) |
| `GUI/refreshTrapIms.m`, `refreshSegIms.m` | trap crops and image strip + overlays + lineage arrows + focus panel |
| `GUI/refreshTracks.m`, `refreshTrackPlot.m` | derived track/lineage arrays and the track plot |
| `GUI/refreshPosImage.m`, `refreshPosImSeg.m` | position overview |
| `GUI/adjustNormGUI.m` | normalisation dialog |
| `matlab/+BABYutil/*radii*.m, xy_to_radial.m, px_py_to_logical.m` | outline geometry |
| `matlab/palette.m` | named colour table. **Not referenced by babyGUI** (grep); all GUI colours are literal RGB |

External MATLAB dependencies: GUI Layout Toolbox (`uix.*`), `impoint`/`makeConstrainToRectFcn` (IPT), `splinefit`
(`matlab/external/splinefit`), `Progress` (`matlab/external/progress`), `relativepath`, `pca`, `quantile`, `exppdf`.

## 2. Data model used by the GUI

Indexing is 1-based. Images are `[row, col] = [H, W]`; points are `[x, y] = [col, row]` in trap-tile pixels.

| Item | Shape / type | Meaning |
|---|---|---|
| `cTimelapse.cTimepoint(tp).trapInfo(trap)` | struct | `cell`, `cellLabel` (parallel arrays), `cellsPresent`, `segCenters`, optional `modifiedon`, `cellOriginal`, `cellLabelOriginal` |
| `...cell(ci)` | struct | `cellCenter` [x y]; `cellRadii` 1xN; `cellAngle` 1xN rad, `atan2(dy,dx)` with y = row (down in data); `cellRadius` = mean radii; `segmented` sparse bool HxW **outline** (not filled); optional `autogen` bool, `focusStack` (0.5 steps), `modifiedon` (datenum, days) |
| `cTimepoint(tp).trapLocations(trap)` | `xcenter`, `ycenter` | trap centre in position pixels |
| `cTimelapse.cellsToPlot` | sparse [trap x label] | "selected" cells |
| `cTimelapse.cellMothers` | sparse [trap x label] | value = mother label of the column's label; 0 = none. Initial `sparse(100,1e3)` |
| `cTrapSize.bb_width/bb_height` | half sizes | trap tile = `2*bb+1`; without traps the tile is the whole image |
| `cExperiment.marks.<name>{pos}` | uint16 Nx2 `[trap, guiTp]` | names `forCuration`, `isCurated` (`GUI/babyGUI.m:854-958`) |
| `cExperiment.metadata.logTimes` | [npos x ntp_all] | minutes |

**Two timepoint index spaces.** `tpInds` = `find(timepointsProcessed)` or, if none, `timepointsToProcess`
(`GUI/babyGUI.m:550-554`). GUI timepoint `t` (1..`ntimepoints`) maps to `cTimelapse` index `tpInds(t)`. Marks store
GUI indices. Several places confuse the two (B2). The port should use one explicit mapping.

### Derived state (not persisted)

| Field | Shape | Rebuilt by |
|---|---|---|
| `cellLabels{trap}` | sorted unique non-zero labels over `tpInds` | `refreshCellLabels` (all traps on pos load; current trap after edits) |
| `cellTracks` | bool [ncells x ntp] | `refreshTracks` |
| `cellLocs` | [ntp x ncells x 2] centres, NaN if absent | `refreshTracks` |
| `currentDaughterInd` | [ncells x ntp] local daughter index or NaN, row = mother | `refreshTracks` |
| `births` | bool [ncells x ntp], row = mother | `refreshTracks` |
| `currentColours` | [ncells x 3] | `refreshColours` |
| `trackColours` | [100 x 3] `jet(100)` randomly permuted | `refreshTrackColours` (every trap set) |
| `cachedAreas{trap,guiTp}(ci)` | filled-outline area px | `getCellArea` |
| `channelNormalisation.<channel with \W -> _>` | [min max] in [0,1] units | auto/adjust norm; cleared on position change |
| `trapIms{ch}` | [tH_src x tW_src x n_tiles] double, x0.8 | `refreshTrapIms` |
| `posIm`, `posSegIm` | HxWx3 | overview |

**"Current cell" is the index in the cell listbox, not a label.** `currentCell` returns `[]` when value is 0.
Label = `cellLabels{trap}(currentCell)`. After labels are removed/added the same index may mean another cell.

`refreshTracks` algorithm (`GUI/refreshTracks.m`):
1. Build `cellTracks`, `cellLocs`.
2. **Mutates data**: zero `cellsToPlot` for labels not present; zero `cellMothers` entries where daughter or mother
   label is not present (does not set `haschanged`).
3. Scan timepoints: among cells with a mother present and not yet "consumed", for each mother take the first such
   daughter (order of `cellLabel`) as its current daughter, mark consumed, set `births(mother,t)`. Further new
   daughters of that mother at the same tp stay unconsumed (may become current/birth later).
4. `currentDaughterInd(mother,t)` = current daughter if present at `t`.

## 3. State properties and setter side effects

Constants (`GUI/babyGUI.m:129-205`): zoom levels `[0.5 0.6 0.7 1 1.5 2 2.5 3 4 5]` (default 1.5);
`zoomactivescale=2`; knot options `[4 6 8 10 12 16]`; `MaxTrackColours=100`; `boxScale=1.5`; `cpointScale=3.5`;
`alphascale=0.8`; `autosave=true`.

`dimensions` (px): `lh`15, `sh`20, `ch`30, `sp`3, `impad`3, `xaxis`30, `yaxis`30(unused), `minWidth`400,
`minHeight`300(unused), `ctrlHeight`370, `ctrlWidth`500, `posHeight`/`posWidth`370 (unused), `trackHeight`50,
`slideHeight`20, `tabWidth`65, `screenHeightPad`70.

| Property | Set side effects |
|---|---|
| `currentPos` | no-op if same. `saveTimelapse()` (old pos); reset normalisation; load timelapse; `imcache.loadTimelapse/addPos`; update tile size (flag window update); channel list; "save stack" popup keeps same channel name; `tpInds`, `ntimepoints` (clamp current tp); `ntraps`; clear area cache; pad `cellsToPlot`/`cellMothers` rows to ntraps; rebuild `cellLabels`; `times` = `logTimes(pos,tpInds)`, divided by 60 and labelled "Time (hours)" if max>600, else "Time (min)"; else 1..n "Time point" (`GUI/babyGUI.m:508-597`). Does not itself redraw |
| `currentTrap` | validates; **always** runs (even if same): `refreshTracks`, `refreshTrackColours` |
| `currentTimepoint` | no-op if same; clamp `dragtp` to `[max(1-t,-nT), min(ntp-t,nT)]`; reset zoom centre; `refreshTrapIms` |
| `currentChannels` | cellstr validated against available; no redraw |
| `currentCell` | reset zoom centre; set listbox value (user listbox clicks bypass this, B9) |
| `imzoom` | `UpdateWindowElements()` (no screen adapt), sync popup, `refreshSegIms` |
| `zoomactive` | set checkbox, `refreshSegIms`; getter resets zoom centre whenever checkbox state changed |
| `zoomcentre` | lazily = current cell centre at `tp+dragtp`, else `[srcH/2, srcW/2]` (x/y swapped, B10) |
| `zoomoffset` (get) | `round(2*centre - [tW,tH]/2)` clamped to `[0, 2*src - tile]` |
| `srcOffset` (get) | `round(xslider*(srcW-tW))`, `round(yslider*(srcH-tH))`; 0 if not cropped |
| `layout` | sets popup; default `horizontal` if context<1 else `vertical` |
| `title` | figure name: `"<saveFolder> - <metadata.date>"` (Omero: dataset name - date) (`GUI/babyGUI.m:295-304`) |
| `Enable` | 'on'/'off' on every ctrl with `Enable`, time slider, x/y sliders (stay off if tile == source), then re-validate focus checkbox |
| `posImFromCache` | checkbox value; refresh overview. Default true if image cache has `savedir`, not Omero, and first raw image file is missing (`GUI/babyGUI.m:274-285`) |
| `dofocusannot` | checkbox (asserts enabled), `refreshSegIms` |
| `dragtp` (private) | tile offset from current tp on which draggables/zoom act; set by right-click in `editoutline`/`setactive`; 0 after jumps |

Initial channel: first channel whose name contains `field|dic|tl|phase` (case-insensitive), else first channel.
Initial pos channel = first trap channel. Startup: window (auto-adapt) -> title -> close callback -> controls ->
colours, strip, overview, track plot -> enable. A `Progress` (Java) dialog object is created up front.

## 4. Visual layout

### 4.1 General
- Single figure, no menu bar, **not resizable**, centred on screen, default grey background (`UW:225-240`).
- All top-level elements are placed in absolute pixels; origin bottom-left.
- Fonts: MATLAB uicontrol defaults everywhere; **bold** only for the static text labels listed. No custom widget
  colours, **no tooltips anywhere** (grep `tooltip` in `@babyGUI`: none).
- Elements: `ctrl` panel (500x370), `pos` axes (overview, no ticks), `imAx` (image strip, no ticks), `track` axes
  (no y ticks; x axis + xlabel drawn in a 30 px band below it), `slider` (time), `xslider`, `yslider` (crop).

Sizes (`UW:26-45`): with tile `tW x tH`, context `n`, `nC` channels, zoom `z`:
`imW = 3 + (tW+3)(2n+1)`, `imH = 3 + (tH+3) nC`; on screen `imzoomW = round(z imW)`, `imzoomH = round(z imH)`.
`scrW = round(0.96*screenW)`, `scrH = screenH - 70` (105 on Windows). `posAspect = imSize(2)/imSize(1)` (W/H).
`trackH` = 50 / 100 / 200 (Small/Medium/Large).

### 4.2 Image-axis orientation (important)
`imAx` and `pos` are created with `axes(...)` + low-level `image('CData',...)` and never set `YDir`, whereas
`@babyCreateGUI` and `@posOverviewGUI` set `YDir='reverse'` explicitly. The comment "image axes are flipped"
(`UW:432`) and the click offsets agree. **Inference (strong): images are displayed with data row 1 at the BOTTOM**
(vertically flipped relative to `imshow`): first channel is the bottom row, focus stack 1 is at the bottom, y-slider 0
(bottom) shows rows from 1. Verify against a screenshot before porting; reproduce it (flip the view, not the data).

### 4.3 Vertical layout (default)
```
+--------------------------------------------------------------------+
|   (W1)  [ image strip imAx : imzoomW x imzoomH ]     [y 20] (W1)   |
|   (W1)  [ x slider        : imzoomW x 20       ]                   |
| [ track axes: (figW-3) x trackH ]                                  |
|   x-axis labels band (30)                                          |
| [ time slider: (figW-3) x 20 ]                                     |
| [ control panel 500 x 370 ]   (Wspacer2)  [ pos 370*aspect x 370 ] |
+--------------------------------------------------------------------+
```
(`UW:103-134, 291-329`; vertical gaps 3 px.) `posW = round(370*aspect)`; `fixedW = 9+500+posW`;
`fixedH = 18+370+trackH+30+40`; `imPanelW = max(imzoomW+23, fixedW-6)`; `figW = 6+imPanelW`; `figH = fixedH+imzoomH`;
`W1 = (figW - imzoomW - 23)/2`; `Wspacer2 = figW - fixedW`. Strip centred; overview right-aligned.

### 4.4 Horizontal layout
```
+------------------------------------------------+-------------------------+
|        (H1)                                    | [ control panel         |
| (W) [ image strip imzoomW x imzoomH ] [y] (W)  |   500 x 370 ] (top)     |
| (W) [ x slider ]                               |                         |
|        (H1)                                    |       (H2)              |
| [ track axes imPanelW x trackH ] + 30px labels | [ pos posW x posH ]     |
| [ time slider imPanelW x 20 ]                  |   (bottom; centred W2)  |
+------------------------------------------------+-------------------------+
```
(`UW:136-179, 331-373`) `posW=500`, `posH=round(500/aspect)`; if `posH+370 > scrH`: `posH=scrH-370`,
`posW=round(posH*aspect)`, `W2=(500-posW)/2`. `fixedW = 12+500+20`; `fixedHleft = 15+trackH+30+40`;
`fixedHright = 9+370+posH`; `imPanelW = max(imzoomW+23, 400)`; `figW = fixedW-23+imPanelW`;
`figH = max(fixedHleft+imzoomH, fixedHright)`; `W = (figW-imzoomW-526)/2`; `H1=(figH-imzoomH-fixedHleft)/2`
(strip centred vertically); `H2 = figH-fixedHright`. Right column starts at `x = 6+imPanelW`.

### 4.5 Large overview layout
```
+------------------------------------------------+------------------------+
|        (H)                                     |                        |
| (W1)[ image strip ] [y]                        |                        |
| (W1)[ x slider ]                               |   pos overview         |
|        (H)                                     |   posW x posH          |
| [ track axes imPanelW ] + labels               |   (full height)        |
| [ time slider imPanelW ]                       |                        |
| [ control panel 500 x 370 ] (W2)               |                        |
+------------------------------------------------+------------------------+
```
(`UW:181-219, 375-424`) `posH=scrH`, `posW=round(posH*aspect)`; `fixedW=12+posW+20`;
`fixedH=15+trackH+30+40+370`; after adapting: `posH=max(scrH, fixedH+imzoomH-6)`, `posW=round(posH*aspect)`;
`imPanelW=max(imzoomW+23, 400, 500)`; `figW=9+posW+imPanelW`; `figH=posH+6`; `W1=(figW-imzoomW-posW-26)/2`;
`H=(figH-imzoomH-fixedH)/2`. Entering this layout forces "Scroll pos image" on (`UW:420-423`).

### 4.6 Fitting to screen (`UW:47-97`)
`adapt=true` at startup and on layout / track-size change. `adaptZoom(padW,padH)`: if too big, choose the largest
smaller zoom level that fits (minimum level if none). `adaptContext(padW)`: reduce context until width fits.
Order: vertical = zoom then context; other layouts = context then zoom. Padding args: vertical zoom/tiles
`(6, fixedH)`, context `(6)`; horizontal/overview `(fixedW, fixedH[left])`. `adaptTileDims` (**always**, also for
manual zoom/context/channel changes): if still too big, shrink the displayed tile to
`tW = max(floor(((scrW-padW-3)/(2n+1) - 3)/z), 10)`, `tH` analogously with `nC`; the x/y sliders then pan the crop
(one common offset for all tiles).

### 4.7 Control panel
Panel is split by an HBox into two equal columns (~248 px, 3 px spacing) (`IC:13-16`).

Left column (top to bottom; heights `[15, stretch(~166), 20, 20, 27, 30, 15, 20, 33]`):
```
Left/right click actions:                      (bold)
[ listbox of 12 edit modes                  ]
Edit mode:   [popup outline mode v]            (2:3, bold label)
Add mode:    [popup add mode     v]            (2:3, bold label)
Copy from:   [prev (C)]   [next (c)]           (4:3:3, bold label)
[ Reset outline to segmented ]
[x] Show outlines (f)     [ ] Zoom to active (w)
Number of knots:    [popup v]                  (3:2, bold label)
[Save cTimelapse...]      [Save cExperiment...]
```
Right column: tab panel (tabs **Navigate | Options | Annotate**, tab width 65, padding 3).

Navigate (heights `[20, stretch, stretch, 30, 45, 45]`):
```
[ position popup v ]
[ trap listbox     ]
[ cell listbox     ]
[ Jump to last modified... ]
+- Image cache (N MB) ----------------------+
| [ Preload... ]        [ Clear... ]        |
+- Local image cache -----------------------+
| [ Create... ]   [ Load... ]   [ Save... ] |
+-------------------------------------------+
```
Options (heights `[20,20,20,30,30, 35, 15 x8, stretch]`):
```
[layout v] / [zoom v] / [context v]
[Trap channels...]   [Pos channel...]
[Auto norm...]       [Adjust norm...]
+- Track display options -------------------+
| [type v]                [size v]          |
+-------------------------------------------+
[x] Update pos image
[ ] Scroll pos image
[ ] Make pos image from cache
[ ] Reverse space bar (r)
[x] Display orphan tracks (o)
[x] Display lineage arrows (l)
[x] Refresh track plot (T)
[ ] Use cartesian spline
```
Annotate (heights `[15,30,30,24,24,24,20,30,50, stretch]`):
```
Save stacks to:                               (bold)
<path label, wraps at 50 chars>  [Change...](60px)
[channel v]                 [Save stack...]
[Mark] / [Unmark] for curation.               (5:1:5:7; "/" and suffix bold)
[Mark] / [Unmark] as curated.
[Prev] / [Next]  curated.
[ ] Focus annotation mode
[ Next with unassigned focus (n)... ]
+- Cell selection for this trap ------------+
| [Select all lineages]    [Unselect all]   |
+-------------------------------------------+
```

## 5. Control inventory

Controls are disabled only while `Enable='off'` (loading, position change, saving, preload); extra conditions noted.

| Group | Label / type | Default | Callback -> effect |
|---|---|---|---|
| Left | listbox "Left/right click actions:" | item 1 | `updateEditMode` -> `updateCell` (section 8.0). Items in order below |
| Left | popup "Edit mode:" (`outlinemode`) | `Morph to click (1)` | same callback. Items: `Morph to click (1)`, `Drag contour (2)`, `Drag rectangle (3)` |
| Left | popup "Add mode:" | `Best guess (b)` | none (read at click). Items: `Best guess (b)`, `Add as bud (B)`, `Add as rod (r)` |
| Left | button `prev (C)` / `next (c)` | | copy outline of active label from GUI tp-1 / +1 into current tp (8.4) |
| Left | button `Reset outline to segmented` | | restore original outline (8.4) |
| Left | checkbox `Show outlines (f)` | on | redraw strip + current trap on overview |
| Left | checkbox `Zoom to active (w)` | off | redraw strip |
| Left | popup "Number of knots:" `default,4,6,8,10,12,16` | `default` | resample active outline (8.4). `default` only warns "not implemented" |
| Left | button `Save cTimelapse...` | | force dirty, `saveTimelapse` (no file dialog) |
| Left | button `Save cExperiment...` | | force dirty, `saveExperiment` |
| Nav | popup position (`cExperiment.dirs`) | start pos | `updatePos`: disable, save timelapse, set pos, trap=1, select cell, redraw all, update cache title, enable (B8) |
| Nav | listbox traps `Trap N` + flags | 1 | `updateTrap`: set trap, redraw strip, overview, cell list, `updateCell` |
| Nav | listbox cells `Cell <label>` | 1 | `updateCell` (does not re-centre zoom, B9) |
| Nav | button `Jump to last modified...` | | jump to max `trapInfo.modifiedon` in this position, and the cell with `modifiedon >= max`; warns if none |
| Nav | panel `Image cache (%u MB)`: `Preload...` | | progress bar; load all timepoints of each displayed channel; error dialog on failure |
| Nav | `Clear...` | | `imcache.clearcache` (no confirmation), reload crops |
| Nav | panel `Local image cache`: `Create...` | | folder picker, write `ImageCache.txt` (experiment id), confirm overwrite |
| Nav | `Load...` | | folder picker, verify id, use as on-disk cache |
| Nav | `Save...` | | `imcache.saveLocal(currentPos, currentChannels)` |
| Opt | popup `Vertical layout`, `Horizontal layout`, `Large overview` | by context | relayout with screen adapt + redraw strip (B11) |
| Opt | popup `0.5x zoom` ... `5.0x zoom` (`%0.1fx zoom`) | 1.5x | `imzoom` setter |
| Opt | popup `+k/-k context time points`, k=0..8 | 2 | set context, relayout (no adapt), reload crops, redraw |
| Opt | button `Trap channels...` | | multi-select dialog "Pick channels to display" (200x150); relayout, reload, redraw |
| Opt | button `Pos channel...` | | single-select "Pick a pos channel to display"; redraw overview |
| Opt | button `Auto norm...` | | pick channel if >1; quantiles q=[1e-4, 0.9999] of current trap/tp crop (cache units in [0,1]); range = `lo + ([0,1]-q0)*(hi-lo)/(q1-q0)`; reload, redraw |
| Opt | button `Adjust norm...` | | non-modal dialog (7.6) |
| Opt | popup track type: `Standard`, `Daughter areas`, `Vertical location` | Standard | redraw track plot |
| Opt | popup track size: `Small`(50), `Medium`(100), `Large`(200 px) | Small | relayout with adapt + redraw strip |
| Opt | checkbox `Update pos image` | on | gate for all overview redraws (no callback) |
| Opt | checkbox `Scroll pos image` | off | redraw overview on every slider move; forced on in overview layout |
| Opt | checkbox `Make pos image from cache` | auto | redraw overview |
| Opt | checkbox `Reverse space bar (r)` | off | space steps backwards |
| Opt | checkbox `Display orphan tracks (o)` | on | redraw track plot |
| Opt | checkbox `Display lineage arrows (l)` | on | redraw strip |
| Opt | checkbox `Refresh track plot (T)` | on | if off, track plot is frozen (no redraw) |
| Opt | checkbox `Use cartesian spline` | off | no callback; affects subsequently generated outlines |
| Ann | path selector `Change...` | cwd | folder dialog for stack export |
| Ann | popup channel + `Save stack...` | first | `cTimelapse.exportStacks(dir, channel, currentTimepoint, currentTrap)` (8.6, B2) |
| Ann | `Mark`/`Unmark` for curation | | set/remove `[trap,tp]` in `forCuration`; update trap list and plot. Omero: adds tag |
| Ann | `Mark`/`Unmark` as curated | | same for `isCurated` |
| Ann | `Prev`/`Next` curated | | jump to previous/next curated (trap,tp) in (trap,tp) order, no wrap; warning dialog if none marked (B3) |
| Ann | checkbox `Focus annotation mode` | off | **enabled only if** cache channels include `brightfield` (case-insens.), context>0, and all `brightfield_*` channels (if any) are displayed; forced off otherwise (`GUI/babyGUI.m:1103-1120`) |
| Ann | `Next with unassigned focus (n)...` | | first (trap, then tp) cell lacking `focusStack`; else help dialog "All cells have an assigned focus..." |
| Ann | `Select all lineages` | | `autoSelectLineages(trap)`: selected = all cells with a mother plus all mothers (replaces selection) |
| Ann | `Unselect all` | | `cellsToPlot(trap,:)=0` |
| Ann | (commented out) cExpt "samples" buttons | | not available; do not port (`IC:275-282`) |

Edit-mode listbox items (`GUI/babyGUI.m:156-169`), with shortcut: `<no action> / set active (s)`,
`Edit outline / set active (e)`, `Add outline / set active (a)`, `Add new cell / set active (A)`,
`Remove outline / set active (x)`, `Remove cell / set active (X)`, `Join tracks / set active (q)`,
`Break tracks / set active (d)`, `Select / deselect cells (z)`, `Select / deselect lineages (Z)`,
`Set daughter / set active (g)`, `Unset daughter / set active (G)`.

**Trap list flags** (appended in order, `GUI/babyGUI.m:487-505`): ` [*]` has cells, ` [+]` has selected cells,
` [.]` marked for curation (any tp), ` [C]` marked curated (any tp).

## 6. Keyboard and mouse

### 6.1 Keys (`IC:392-510`, figure `WindowKeyPressFcn`)
Ignored while disabled. Also returns if `event.Source` is a UIControl (intent: native control keys only;
exact focus behaviour in MATLAB is an open question).

| Key | Action |
|---|---|
| Left / Right | timepoint -1 / +1 (stops at ends); redraw, move marker, refresh overview |
| Space | +1, or -1 if "Reverse space bar" |
| `t` | next trap (no wrap, no previous-trap key); Shift+t toggles "Refresh track plot" and redraws |
| `r` | add mode = rod; Shift+r toggles "Reverse space bar" |
| `f` | toggle outlines |
| `w` | toggle zoom to active |
| `o` | toggle orphan tracks |
| `m` | track plot: toggle Daughter areas <-> Standard |
| `l` | toggle lineage arrows |
| `0` | zoom = 0.5x (minimum) |
| `6` / `8` | knots = 6 / 8 **and apply** to active cell |
| `c` / `C` | copy outline from next / previous tp |
| `n` | jump to next unassigned focus |
| `s e a A x X q d z Z g G` | select edit mode (case sensitive) |
| `1 2 3` | outline mode: morph / drag contour / drag rectangle |
| `b` / `B` | add mode best guess / bud |

No other shortcuts: no undo, save, or cell up/down keys (native listbox arrows only when focused).

### 6.2 Mouse

| Target | Input | Effect |
|---|---|---|
| image strip | left ('normal') | mode-dependent edit (8) |
| image strip | right or Ctrl+left ('alt') | mode-dependent select (8) |
| image strip | Shift/middle ('extend'), double-click second event ('open') | ignored |
| overview | any button | select trap whose centre is nearest the click; redraw (`IC:354-371`) |
| knot (blue point) | drag | reshape outline (8.3) |
| centre/handle (green) | drag | dragpoints: move centre; dragrect: rotate+scale; **Ctrl** (mac: **Alt/Option**) + drag: translate |
| time slider | drag/click | tp = `round(v*(ntp-1)+1)`; live redraw; overview refreshed on release (live if "Scroll pos image") |
| x / y slider | drag | pan crop (all tiles), live |
| track plot | - | no interaction |
| scroll wheel | - | **no scroll handling anywhere** |

Time slider uses MATLAB default steps (arrow 1%, trough 10% of range), so arrow clicks may move 0 or >1 frames.
Clicks in the strip act only if `Enable='on'`. Inference: a click landing exactly on a red outline, arrow or point
object is captured by it and does not reach the image callback; a port should let clicks pass through overlays.

### 6.3 Click-to-pixel mapping (`ET:10-65`)
Axis coords = unzoomed mosaic pixels. `x = xclick-0.6`, `y = yclick+0.6` (cursor hot-spot fudge).
`column = floor((x-3)/(tW+3))`, `row = floor((y-3)/(tH+3))` (0-based); clicks in padding ignored;
`timepoint = currentTp - nT + column` (ignored outside 1..ntp); any channel row is equivalent.
`cellPt = [x - (3+column(tW+3)), y - (3+row(tH+3))]`, then `+ srcOffset`, or if zoom-to-active is on
`(cellPt + zoomoffset)/2`. Result approximates 1-based tile pixel coords (about -0.6 in x, +0.6 in y relative to
pixel centres). Note the zoom transform is applied for any clicked column although only the `tp+dragtp` tile is
zoomed (B12). A port should invert the exact view transform per tile.

"Nearest cell" = smallest Euclidean distance from `cellPt` to `cellCenter`, **no threshold**, at the clicked tp.

## 7. Rendering

### 7.1 Trap crops and normalisation
`imcache.getTrapTimepoints(pos, trap, channel, tps)` returns doubles in [0,1] (z max projection, traps padded with
1.2x image mean). `tps = max(1,t-nT):min(ntp,t+nT)`. If a channel has manual/auto range: `clip((I-a)/(b-a),0,1)`.
Then `x 0.8` (`GUI/refreshTrapIms.m`). Otherwise brightness follows the cache's per-trap running min/max over
**loaded** timepoints (so it can change as more are loaded).

### 7.2 Image strip (`GUI/refreshSegIms.m`)
- Background white; the column of the current tp (width `tW+6`, incl. padding) has R,B = 0.85 (light green).
  Columns beyond the experiment ends stay blank.
- One column per tp, one row per channel (channel 1 at bottom, see 4.2); 3 px padding.
- Per tile: grey -> RGB; for each cell, apply to outline-mask pixels `v`, per colour component `c` of its colour:
  - normal: `v' = 0.5c + 0.5*sqrt(v)`
  - `autogen` cell: `v' = (0.35 + 0.65c)*sqrt(v)`
  - cells composite sequentially. No filled overlays, no text labels.
- In drag edit modes the active cell on tile `tp+dragtp` is **not** painted (drawn as a red line instead).
- Zoom to active: only tile `tp+dragtp` is `imresize(x2)` (bicubic) and cropped at `zoomoffset`; others cropped at
  `srcOffset`. No lineage arrows on the zoomed tile.
- Show outlines off: no outlines, arrows or draggables.

### 7.3 Colour assignment by edit mode (`GUI/babyGUI.m:371-418`)
| Mode | Colours (RGB 0-1) |
|---|---|
| setactive, removeoutline, breaktracks | by track: `trackColours[(label-1) mod 100]` |
| editoutline, addoutline, addcell, removecell, swaptracks | all `[0.1,0.1,0.9]`, active `[0.7,0.8,0]` |
| selectcells, selectlineages | unselected `[1,0,0]`, selected `[0,1,0]` (active not distinguished) |
| setdaughter, unsetdaughter | all `[0,0,1]`, active `[1,1,0]`, active cell's daughters `[0.8,0.5,0]` |

`trackColours` = `jet(100)` shuffled anew **every time a trap is selected** (not stable between visits).

### 7.4 Lineage arrows
For each non-zoomed tile and each cell that is its mother's *current* daughter at that tp, with mother present:
arrow from mother centre to daughter centre, mother's colour, line width 2 (0.5 branch is unreachable),
`quiver(..., MaxHeadSize=10)` without auto-scaling; skipped if either end is outside the visible crop.

### 7.5 Focus annotation overlay
When on: overlays are drawn only on the current-tp tile (other tiles plain grey). Colours: active cell G=1, R=B=
`0.8 - 0.5/(1+20*(|s-f|/nS)^4)` on stack channel `s` when its focus `f` is known (else 0.8); cells with focus
`[0.8,0.8,1]`; cells without `[1,0.8,0.8]`. (autogen styling not used.)
The tile at tp-1 is replaced by a focus picker; to make room, earlier tiles show the next timepoint (positions
`t-nT..t-2` show tps `t-nT+1..t-1`) (`GUI/refreshSegIms.m` loop, `tt=t+1`).
Picker: `sW = 2*round(tW/6)+1`, `sH = 2*round(tH/6)+1`, `mH = round(sH/2)`, one panel per focus channel (`nS` =
number of `brightfield_*` shown, or 1 for `brightfield`), stacked from offset
`faOff = round((mosaicH - (12nS + (nS+1)mH + nS sH))/2)` (asserts it fits), centred horizontally in the column.
Each stack: crop `sH x sW` around the active cell centre (trap centre if none; 0.8 grey outside image) inside a
3 px border; above/below/between stacks "mid" marker blocks of height `mH`; period `sH+mH+12`. Borders and
markers are grey 0.8, turned green (G=1): stack `s` if `f in [s-0.25, s+0.25)`; bottom marker if `f<0.75`; marker
after `s` if `f in [s+0.25, s+0.75)` (top one: `f >= nS+0.25`). Code builds the crop as `sW x sH` then indexes
`(y,x)`: transposed if `sW != sH` (B13).

### 7.6 Adjust-normalisation dialog
Title "Adjust normalisation...", non-modal, position `[2/3 screenW, 1/3 screenH]`, size `screenW/3 x 90`.
Left: channel listbox (200 px, displayed channels). Right: `Min:` slider and `Max:` slider (label 40 px, range
0..1, defaults stored range or 0/1). Any change stores `[min,max]` and redraws live. No OK/Cancel, no check that
min<max, not persisted.

### 7.7 Track plot (`GUI/refreshTrackPlot.m`)
x = `times`, limits `[min(times,0), max(times,1)]`, label "Time (hours)/(min)/Time point". Skipped entirely if
"Refresh track plot" is off. Draw order: curated marks (green `[0,1,0]`, width 1.5, full height), curation marks
(orange `[0.8,0.5,0]`, 1.5), data, current-time line (grey 0.5; `slider_update` moves it without full redraw).

| Type | Content | y limits |
|---|---|---|
| Standard | each cell on its own row: horizontal segment per contiguous presence run, `o` filled markers at both ends, `currentColours`; dotted grey `0.4` line (w1) from mother row at `t_start-1` to daughter row at `t_start`. Orphans (no mother and not a mother) hidden if option off | `[0.5, nrows+0.5]` |
| Daughter areas (needs active cell) | volume `4/3 pi (sqrt(A/pi))^3` (px^3) as dots: active cell and each of its daughters in their colours; dotted grey vertical lines at births | `[0, max]` |
| Vertical location | centre y vs time per cell (solid lines); solid grey mother-daughter connectors | data range +/-5%; degenerate: `[m, m+1]`, m=max(y,0) |

Row order (Standard; row 1 at bottom): intended = lineage trees depth-first (parent before daughters, siblings by
first appearance), trees ordered by root start, orphans last (on top) by start. Implementation builds an
`n x n` key matrix (default n+1), sets mother column to 0, inherits mother's key row and uses `sortrows`; it
stores sort *permutations* instead of ranks (B4).

### 7.8 Position overview (`refreshPosImage.m`, `refreshPosImSeg.m`)
- Source: z-max of pos channel at current tp, or (from cache) trap crops pasted back at trap locations on zeros.
- Normalise by quantiles `[1e-4, 0.9999]` (non-zero pixels only in cache mode), clip, x0.8.
- With traps: pixels outside all trap boxes (`halfW=round((srcW-1)/2)`) x0.7; current trap gets a 3 px frame with
  R,G = `0.4 + 0.6 v/0.7` (yellow), B = darkened v.
- If outlines shown: per trap, outline pixels `sqrt(v)` in **R channel if not selected, G channel if selected**
  (B untouched). Full redraw on tp/trap/pos change; `refreshPosImSeg(trap)` patches one trap after edits (B6).
- Overview ignores `dragtp`, edit mode, autogen and lineage.

### 7.9 Refresh chains
| Trigger | Sequence |
|---|---|
| `updateCell` (mode change, list click, after edits) | colours -> strip (+draggables) -> overview current trap -> track plot |
| image click | edit -> trap list -> cell list -> `updateCell` |
| time change | crops -> strip -> (overview if scroll) -> marker line; key presses also refresh overview. **No** recolour or track redraw |
| trap change | tracks, new colour shuffle -> crops -> overview -> cell list / `updateCell` |
| knot drag | mask write -> red line only (no strip, overview or plot refresh) |

`jumpto(trap,tp,label)`: set trap, `dragtp=0`, tp, cell list, select label (else first), crops, overview, colours,
slider (+redraw), track plot (`IC:807-828`).

## 8. Edit operations

### 8.0 Common rules
- Mode names in order: `setactive editoutline addoutline addcell removeoutline removecell swaptracks breaktracks
  selectcells selectlineages setdaughter unsetdaughter`.
- `L` = active label (0 if trap has no cells). If the trap has cells but none selected: error.
- **No undo/redo anywhere.** The only reversal is "Reset outline to segmented" (and re-doing edits by hand).
- `saveOriginalOutlines(trap,tp)`: before first modification, copy `cell`->`cellOriginal`,
  `cellLabel`->`cellLabelOriginal` (empty template if no cells).
- `markCellOutlineEdit`: `modifiedon=now` on cell and trapInfo, `autogen=false` (if field), drop cached area (B5),
  `haschanged=true`.
- `ensureCellIndex(trap,tp,label)`: index of label, else append (initialise `cell` template and
  `cellsPresent=true` if empty).
- `setContourParams(centre,radii,angles,trap,tp,ci)`: outline points -> boolean mask HxW -> write `segmented`,
  `cellCenter`, `cellRadii`, `cellAngle`, `cellRadius=mean`; then mark edit (`GUI/babyGUI.m:1064-1101`).
- Skipped-timepoint warning printed for empty `trapInfo`.

### 8.1 Click actions by mode
| Mode | Left click | Right click | Scope |
|---|---|---|---|
| setactive | nothing | select nearest; switch to **editoutline**; `dragtp=column-nT` | - |
| editoutline | if clicked tp != current or outline mode = morph: move one knot of **L** to the click (8.2); otherwise nothing (use handles) | select nearest; `dragtp=column-nT` | clicked tp |
| addoutline | add outline for L at clicked tp (8.5); ignored if L already there, unless add mode = best guess and that outline is `autogen` | select nearest | clicked tp (+ neighbours if interpolating) |
| addcell | as above with new label `max(cellLabels{trap},0)+1`; new cell is **not** made active (except the first) | select nearest | clicked tp |
| removeoutline | remove the **nearest** cell (any, not just active) | select; switch to addoutline | clicked tp only |
| removecell | only if nearest cell == active (else error dialog "Only the active cell can be removed. Click on an active outline to remove that cell."): remove label from **all** tps `min..max(timepointsToProcess)` | select; switch to addcell | past and future |
| swaptracks ("Join tracks") | 8.7 | select | clicked tp onwards |
| breaktracks | 8.7 | select; switch to swaptracks | clicked tp onwards |
| selectcells | `cellsToPlot(trap,clicked)=1` | `=0` | whole track (per label) |
| selectlineages | select clicked cell and **all descendants** (recursive; not ancestors) | deselect same set | whole tracks |
| setdaughter | `cellMothers(trap,clicked)=L` (no self/cycle check) | select | per label |
| unsetdaughter | `cellMothers(trap,clicked)=0` | select | per label |

Removing the last cell of a trapInfo resets it to the template (keeping unknown fields); otherwise `cell(i)` and
`cellLabel(i)` are deleted (`@babyTimelapse/removeCell.m`). Lineage/selection of vanished labels is pruned by
`refreshTracks`. Track/add/remove edits then run `refreshCellLabels(trap)` + `refreshTracks`.

### 8.2 Morph to click (`edit_radii_from_point`, `xy_to_radial`)
`d = click - centre`; `R=|d|`; `a = mod(atan2(dy,dx), 2pi)`; `i = argmin |[angles; 2pi] - a|`, wrap N+1->1;
`radii(i)=R`. Centre and angles unchanged. (Plain absolute difference, not circular.)

### 8.3 Drag editing (`updateDraggable.m`)
Active only when mode=editoutline, outline mode != morph, outlines shown, not focus mode, and some knot visible.
On tile `tp+dragtp`, replicated and synchronised on **every channel row**: red outline polyline (closed), green
centre/handle, blue knot points. Points constrained to x in `tile +[-tW, 2tW]`, y `[-tH, 2tH]`.
Display = `real*zsc - zoff`. Every move calls `setContourParams` on the active cell (immediately persisted).
`radii_from_points(P,c)`: `d=P-c`; `radii=|d|`; `angles = pi - atan2(dy,-dx)` (= `atan2(dy,dx)` in [0,2pi]).

- **Drag contour**: points = knots. Moving a knot updates only that knot; moving centre keeps knot positions fixed
  and recomputes all radii/angles.
- **Drag rectangle**: 4 corners = PCA-aligned bounding box of knot offsets, scaled 1.5 about the knot mean; handle
  (green) at `meanPt + 3.5*max(pc2 coord)*pc2`.
  - Corner p drag: opposite corner `mod(p+1,4)+1` fixed; per-PC-axis scale =
    `(new - fixed)/(old - fixed)` in PCA coords (PCA recomputed from current knots each move); apply to centre,
    knots and corners; recompute radii/angles.
  - Handle drag: rotate + uniform scale about knot mean, using old/new handle vectors (scale = length ratio).
  - Handle drag with Ctrl/Alt: translate everything.

### 8.4 Buttons that edit outlines
- **Copy prev/next**: copy centre/radii/angles of label L from GUI tp -1/+1 to current tp (not the drag tile),
  overwriting or creating. Warns if no outline; at the ends it warns then crashes (B7).
- **Reset**: same using `cellOriginal`/`cellLabelOriginal` of the current tp; warns if unavailable. Cannot restore
  a label that no longer exists anywhere (not selectable).
- **Knots**: at `tp+dragtp`. From filled mask get MajorAxisLength `a`, MinorAxisLength `b`, Orientation `o`(deg).
  `t = (0:n-1)*2pi/n`; `t = t - atan((a-b)*tan(t) ./ (a+b+tan(t).^2))` (bug, B14: should be `a+b*tan(t).^2`);
  `t = mod(-o*pi/180 + 2pi, 2pi) + t`; radii from old spline at `t` (radial: periodic spline r(theta); cartesian:
  `|eval_cartesian_spline|`). Centre unchanged.

### 8.5 Adding outlines (`ET:145-245`, `runAutoGen` `ET:558-662`)
`c = round(cellPt)`.
| Add mode | Outline |
|---|---|
| bud | 6 knots at `(0:5)pi/3`, radius 4 |
| rod | 8 knots, offsets x=`[-3,-3,0,3,3,3,0,-3]`, y=`[0,6,9,6,0,-6,-9,-6]` (6x18 capsule; best with cartesian) |
| best guess, new cell or no non-autogen track | 6 knots, radius 8 |
| best guess, existing track | interpolate/extrapolate below |

Best guess with track: templates = nearest non-autogen outlines of L before (`l`) and after (`r`) the clicked raw tp.
All generated outlines get `autogen=true` (overwriting earlier autogen ones). Knot angles come from the left
template; right radii resampled to them. For each tp in `(tL, tR)` exclusive, `f=(t-tL)/(tR-tL)`: centre linear;
per knot `r = cbrt(rl^3 + f (rr^3 - rl^3))`.
- Both sides: **fills the whole gap**; click position is ignored.
- One side only: volumes `V = 4/3 pi (sqrt(A/pi))^3` of the non-autogen track (trim NaN ends), ordered from the
  template outward; `g = diff(V)`; `gEst = sum(w g)/sum(w)` over first <=15 finite values, `w = exp(-k/5)/5`.
  - Extrapolating backwards (click before first): pseudo-left at `tL=t-1`, `t_ref=t`, centre=c, 4 knots;
    `r = 2` if gEst NaN or <=0 else `max(cbrt(max(V0 - d*gEst,10)/V0)*mean(rR), 0.7)`, d = frames to template.
    Fills click tp .. tR-1.
  - Forwards: pseudo-right at `tR=t+1`, `t_ref=t`, centre=c; ratio = 1 if gEst NaN or >=0 (g is reversed) else
    `min(cbrt((V0 - d*gEst)/V0), 2)`; radii = left x ratio. Fills tL+1 .. t.

### 8.6 Outline generation (port exactly)
- **Radial** (default, `get_full_points_from_radii`): sort knots by angle; periodic cubic spline r(theta)
  (`splinefit` with breaks = data, `'p'`: equivalent to an interpolating periodic cubic spline); sample theta from
  `angles(1)` to `+2pi` step `0.33/max(radii)`; `p = round(c + r(cos,sin))`; clamp to `[1,W]`,`[1,H]`; unique.
- **Cartesian** (`cartesian_spline_from_radii`): knot order kept; `t = linspace(0,2pi,N+1)`; periodic cubic
  splines x(t), y(t) through `r cos a`, `r sin a`; `n = round(2.5*polygon perimeter)` samples; round, clamp, unique.
- `px_py_to_logical`: set those pixels true in HxW mask (outline only).
- `eval_cartesian_spline_from_radii(a,...)` evaluates at parameter t=a, correct only for uniform knots from 0.
- `get_outline_from_radii`, `get_points_from_radii` are not called by the GUI.

**Stack export** (`@babyTimelapse/exportStacks.m`, `matlab/save_tiled.m`): uint16 PNG per trap/tp, z slices tiled in
one row, name `<posname>_trap%03u_tp%04u_<channel>.png`, PNG Description = JSON `{experimentID, position, trap, tp,
channel, pixel_size, tilesize, ntiles, layout}`; requires `metadata.exptid` and `metadata.posname`.

### 8.7 Track relabelling (`ET:328-465`)
`new = returnMaxCellLabel(trap)+1` (over `timepointsToProcess`). Loop `TP=min..max(timepointsToProcess)`; changes
apply for `TP >= clicked tp`; also applied to `cellLabelOriginal`.
- **Break** (clicked label C): C -> new from here on. Daughters of C whose first appearance is >= clicked tp get
  mother=new.
- **Join** (active L, clicked C != L): C -> L and existing L -> new (simultaneous, not a swap). Daughters of C
  first appearing >= tp get mother=L; daughters of L first appearing >= tp get mother=new.
- Neither copies the split label's own mother or `cellsToPlot` entry. Focus marks travel with cells.

### 8.8 Focus annotation clicks (`ET:30-135`)
- Click in picker column (tp-1): requires active cell present at current tp. Vertical position (from data-row 0
  side): within stack s image+border -> `focusStack=s`; marker before stack 1 (or below) -> 0.5; marker region after
  s -> `s+0.5`; above -> `nS+0.5`; the 3 px gaps ignored. Then auto-select the first cell (label order) still
  lacking focus. Sets `haschanged` only (no `modifiedon`).
- Click on current tp (either button, any mode): select nearest cell. Other columns ignored.

## 9. Persistence, dirty flags, close

| Flag | Set by | Saved by |
|---|---|---|
| `haschanged` | outline edits, remove cell, break/join, select, (un)set daughter, focus, select/unselect all, "Save cTimelapse..." | `saveTimelapse`: `save(<saveFolder>/<dir>cTimelapse, cTimelapse)` (no cExperiment) |
| `expthaschanged` | marks changes, "Save cExperiment..." | `saveExperiment`: `<saveFolder>/cExperiment.mat` |

- Both no-ops unless `autosave` (true; no UI) and flag set; disable UI while saving; reset flag.
- **Autosave points**: position change saves the timelapse only; window close / object delete saves both, then
  deletes the figure and progress dialog. No prompt, no timer, no backup. Marks persist only at close or button.
- Pruning in `refreshTracks` and row padding do not set the flag.
- `logmsg` (add/remove/relabel messages) notifies the experiment log (`matlab/logmsg.m`).

## 10. Interactions with other components

| Component | Used |
|---|---|
| `ImageCache` | ctor/`cExperiment.imcache`; `stackSize [H W T]`, `channels`, `savedir`, `cachesize()` (bytes of allocated arrays), `loadTimelapse(pos,tl)`, `addPos`, `addPosChannel`, `loadPosChannel(pos,ch,[],bar)`, `getTrapTimepoints(pos,trap,ch,tps)` -> [H,W,T] double, `getTimepointTraps(pos,guiTp,ch,[],'raw')` -> [H,W,ntraps], `clearcache`, `createLocalCache`, `openLocalCache`, `saveLocal(pos,channels)` |
| ImageCache internals | per (pos, channel, trap) uint8 [H,W,T], rescaled to running min/max (`ImageCache.m` `loadTimepointWithoutChecks`); local cache = `ImageCache.txt` + `<pos>/trap_%03u_<channel>.png` square-ish tiled PNG with range in Description; tried before raw images when `savedir` set |
| `babyExperiment` | `dirs`, `marks`, `metadata`, `saveFolder`, `imcache`, `currentPos`, `loadCurrentTimelapse`, `saveTimelapseExperiment`, `saveExperiment`, `channelNames` |
| `babyTimelapse` | data above plus `ReturnNearestCellCentre`, `removeCell`, `returnMaxCellLabel`, `autoSelectLineages`, `exportStacks`, `returnSingleTimepoint`, `returnWholeTrapImage`, `cellInfoTemplate` |
| Omero | title, tagging on marks; drop or abstract |

## 11. Defects, dead code, MATLAB-only workarounds

Bugs (verified by reading; not executed):
- B1 `adaptZoom` computes candidate heights with `imwidth` (`UW:54`); `adaptContext` syncs popup with `0:4` not
  `0:8` (errors if context stays >4) (`UW:79`).
- B2 GUI vs raw tp confusion: `timepoint~=ctp` in editoutline (`ET:303`); `saveStack` passes GUI index as raw tp;
  `clearCellAreas` gets raw tp but cache is keyed by GUI tp.
- B3 Curated prev/next use `sortrows(x,[-1,-1])` / `[1,1]`: timepoints within a trap are not sorted.
- B4 Track ordering assigns sort permutation as rank (`refreshTrackPlot.m` `organiseTracks`).
- B5 Area cache keyed by cell index; stale after removals/index shifts (partly masked by clearing per tp).
- B6 `refreshPosImSeg(trap)` patches `posSegIm`, stale if last full redraw had outlines off.
- B7 Copy prev/next out of range: warns but does not return.
- B8 `updatePos` assigns a label (not an index) to `currentCell`; fails if trap 1 has no cells.
- B9 Listbox cell selection does not reset zoom centre.
- B10 Fallback zoom centre is `[H/2, W/2]`, should be `[x,y]`.
- B11 Layout/track-size change may reduce context without reloading `trapIms`.
- B12 Zoom transform applied to clicks on non-zoomed tiles.
- B13 Focus crop array is `sW x sH` (`ones(sW,sH)`) but indexed (row=y,col=x).
- B14 Knot-angle ellipse correction has misplaced operators (`IC:781`): `a+b+tan^2` should be `a+b*tan^2` (checked numerically).
- B15 `refreshColours` returns early with no cells; `posImClick`/`t` recolour before clamping the cell list.
- B16 `returnWholeTrapImage` assumes traps exist; `refreshPosImSeg` non-`segmented` branch is wrong/dead.
- B17 New labels only consider `timepointsToProcess`/`tpInds`.

Dead/unused: `palette.m` (not used by GUI), `dims.yaxis/minHeight/posHeight/posWidth`, local `boxScale=2`, commented
loop in `refreshTracks`, commented rect code and "hide centres" block, `getACparams.tp`, `getTrackColours` and
`setMark(...,tag_on_omero)` (no internal caller), inactive arrow width 0.5, debug `fprintf` of padding clicks.

MATLAB-only, do not port: `Enable` toggling + `drawnow` (use busy state), `Progress` Java dialog and
`assignin('base',...)`, `splinefit` warning suppression, `frame.fig.UserData`, `hold on` to preserve callbacks,
pre-control struct stub for `posImFromCache`, impoint re-entrancy flag `dragUpdate`, cursor-offset fudge.

## 12. Open questions
1. Confirm display orientation (4.2) with a screenshot.
2. Keyboard behaviour when a listbox/popup has focus (`IC:395-398`).
3. Should colour shuffle per trap visit be kept, or stable per label?
4. Are `timepointsProcessed` ever non-contiguous in real data (decides how much B2 matters)?
5. Which of B3/B4/B14 behaviours do users rely on? Default: fix.
6. Is `focusStack` consumed downstream (not by the GUI beyond display)?
7. Is the local PNG image cache still wanted once images are HDF5-backed? (Controls must map to something.)
8. Omero support in the port?

## 13. Porting notes (suggestions)
- Separate a Qt-free model (trapInfo/lineage operations, outline geometry, track derivation) from views; this also
  makes undo (snapshot per trap) a cheap later addition.
- Use 0-based internally; convert once at import. Store labels, not list indices, for the active cell.
- Image strip and overview: compose numpy RGB arrays with the formulas above into a `QGraphicsView` pixmap; draw
  outline handles and arrows as graphics items (cosmetic pens) with pass-through clicks.
- Track plot: pyqtgraph or `QPainter`; keep fixed pixel heights.
- `scipy.interpolate.CubicSpline(bc_type='periodic')` replaces `splinefit`; `skimage.measure.regionprops`, numpy
  SVD for PCA.
- Keep exact control labels, tab structure, column proportions and default sizes (500x370 control block). Use
  `QShortcut`/`keyPressEvent` with widgets set to not steal these keys.
- Autosave: same trigger points; write HDF5 atomically; save marks on position change too.
