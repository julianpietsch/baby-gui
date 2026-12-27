# Processing backend: segmentation, traps, tracking, lineage, cell selection, outline maths

Paths: `matlab/...` = baby-gui repo; `baby/...` = `python/baby/...` in the baby repo. "Verified" = read in code; "(inferred)" = not executed.
`T` = babyTimelapse, `E` = babyExperiment, `tp` = timepoint. Matlab indices are 1-based; images are (row=y, col=x).

## 1. Purpose & files

| Area | Files (under `matlab/`) |
|---|---|
| BABY client | `@BabyBrain/BabyBrain.m`, `@BabyConfig/BabyConfig.m`, `@babyTimelapse/babySegment.m`, `@babyExperiment/babySegment.m` |
| Traps | `@babyTimelapse/{identifyTrapLocationsSingleTP,generateTrapLocationPredictionImage,trackTrapsThroughTime}.m`, `@babyExperiment/{identifyTrapsTimelapses,trackTrapsInTime}.m` |
| Cell tracking | `@babyTimelapse/{trackCells,trackCellsOverlap,trackCellsOverlapDivide,mmRetrackCells,findMotherIndex}.m` + `@babyExperiment` wrappers |
| Lineage / selection | `@babyTimelapse/{assignMothers,extractMotherDaughterArea,automaticSelectCells,autoSelectLineages}.m`, `@babyExperiment/{babyExtractLineage,autoSelectLineages,selectCellsToPlotAutomatic,selectTPToProcess}.m` |
| Cell/trap helpers | `@babyTimelapse/{isTracked,removeCell,returnCell*,returnMaxCellLabel,ReturnNearestCellCentre,returnTrap*,returnWholeTrapImage}.m` |
| Outline maths | `+BABYutil/*radii*.m, px_py_to_logical, xy_to_radial, GetSubStack, PutSubStack, get_cell_image, min_max_normalise`; `external/splinefit` |
| Script | `experiment_processing.m` |

There is **no** `babyExtractLineage` in `@babyTimelapse`; only the experiment method exists.

## 2. State and data structures

### 2.1 Timelapse properties used here (`@babyTimelapse/babyTimelapse.m`)
| Property | Meaning / default |
|---|---|
| `cTimepoint(tp).filename, .trapLocations, .trapInfo, .trapMaxCell, .server_error` | per tp; `trapLocations(i).xcenter/ycenter` 1-based px in the transformed image |
| `pixelSize` | µm/px, default 0.263 |
| `trapsPresent`, `trapTemplates.positiveExamples[,negativeExamples]` (h×w×n double), `trapTemplateChannel` | |
| `cTrapSize` (dependent) | `bb_width=ceil((w-1)/2)`, `bb_height=ceil((h-1)/2)` |
| `trapImSize` | `2*[bb_height bb_width]+1`; `imSize` if no traps |
| `cellMothers` | sparse, rows=trap, cols=daughter cell label, value=mother label, 0 none; initial 100×1000 |
| `cellsToPlot` | sparse/dense trap×label 0/1; initial 100×1000 |
| `timepointsToProcess`, `timepointsProcessed` | index list / logical array |
| `extractedData`, `metadata`, `channelNames` | |
| `babyBrain` | lazy per-timelapse BabyBrain (not the experiment's); setter copies only channel map and config |

### 2.2 `trapInfo(trap)` (templates: `babyTimelapse.m` cellInfoTemplate/trapInfoTemplate)
| Field | Type | Written by segmentation from |
|---|---|---|
| `segCenters` | `[]` (unused legacy) | - |
| `cellsPresent` | 0/true | non-empty `centres` |
| `cellLabel` | uint16 1×n | `cell_label` (tracker IDs, from 1, per trap) |
| `cell(c).cellCenter` | single [x y], 1-based | `flip(centres(c,:)+1)` |
| `cell(c).cellRadius` | single scalar | `mean(radii)` |
| `cell(c).cellRadii` | single 1×K px | `radii` |
| `cell(c).cellAngle` | single 1×K rad | `pi/2 - angles` (not wrapped) |
| `cell(c).segmented` | sparse logical, trapImSize | 1-px outline rasterised client-side |
| `cell(c).outline_error` | bool | only with `keeperrors` |
| `ellipseDims` | n×2 [major minor] | `ellipse_dims` (units: see 7) |
| `cellVolumes` | n | `volumes` (px^3, conical) |
| `baProbs` | single n×n, row=mother, col=bud | `p_bud_assign`, only with `keep_baprobs` |
| `error` | string | `error` |
| (other modules) `refinedTrapPixelsInner`, `cell(c).autogen` | | |

An empty trap has one placeholder `cell` with empty fields, `cellsPresent=0`, `cellLabel=[]`. In Python use an empty list and keep the flag derivable.

## 3. BabyBrain / BabyConfig (HTTP client) and in-process equivalent

### 3.1 BabyConfig (value class, copied on assignment)
| Param | Type/validation | Note |
|---|---|---|
| `modelset` | set only by BabyBrain | underscores (Matlab field-name form of the hyphenated server ID) |
| `modelset_filter` | char | case-insensitive substring of ID |
| `camera` | char | substring match of `meta.camera` |
| `zoom` | char or int; int stored as `'60x'` | equality with `sprintf('%ux',meta.optical_zoom)` |
| `channel` | char/cellstr | experiment channel names |
| `nstacks` | int vector, one per channel | |
| `zstacks` | int vector or cell per channel, 1-based | len must equal `nstacks` |
| `url` | `^https?://...\/$`, default `http://127.0.0.1:5101/` | drop in port |
| `version` | constant `'v0.30.1'` | compared with server ignoring patch number (`BabyBrain.m:49`) |

### 3.2 Every HTTP request and its replacement
| Matlab | HTTP | server.py behaviour | In-process Python |
|---|---|---|---|
| `updateServerDetails` (`:48`) | `GET /` | `{'baby':__version__}` (v0.30.8 now) | `baby.__version__`; check unnecessary |
| `updateServerDetails` (`:54`) | `GET /models?meta=true` | `modelsets.meta()` cached for server life | `modelsets.meta()` -> `{id: {species,device,channel,camera,optical_zoom,z_sections,pixel_size}}` |
| `get_session` (`:345`) | `GET /session/{id with _ -> -}` | 404 unknown; loads runner in a thread; returns uuid | `brain = modelsets.get(id, suppress_errors=True, error_dump_dir=...)` (cache it); `crawler = BabyCrawler(brain)` = one session |
| `activeSessions` (`:107`) | `GET /sessions` | sessions with `runner` = 'pending'/'ready' | not needed (model load is a blocking call; run it off the UI thread) |
| `queue_image` (`:428`) | `POST /segment?sessionid=` multipart `dims, bitdepth, img, [pixel_size, assign_mothers, return_baprobs, refine_outlines, with_volumes]` | 403 invalid/pending session; 400 wrong depth (`dims[3]!=brain.depth`); 100 MB limit; starts `crawler.step(img, parallel=True, njobs=-2, **kwargs)` | `crawler.step(batch, pixel_size=px, assign_mothers=..., return_baprobs=..., refine_outlines=..., with_volumes=..., parallel=True, njobs=-2)` |
| `get_segmentation` (`:435`, timeout 600 s) | `GET /segment?sessionid=` | waits up to 600 s (408); `edgemasks` -> 1-based (rows, cols) lists; every remaining ndarray set to `null`; `jsonify` | return value of `step` |

`modelsets.get` downloads model files on first use. Server limits (`MAX_SESSIONS=20`, `MAX_RUNNERS=3`; the `=1` in `main()` is a no-op local, `server.py:496`) are only memory management.

### 3.3 Config selection (`BabyBrain.set.config`, `updateServerDetails`)
1. Experiment z-stack map `channel_nzstacks` (name -> nz; from acquisition metadata, `nzstacks` getter; may be empty).
2. Model filtering (only if map non-empty): split `meta.channel` on `+`; broadcast scalar `z_sections`; each model channel is widened by the channel map (`phase -> {'tl'}` added by default; user adds via `map_channel(model, expt)`); match experiment channels with case-insensitive **substring**. Keep models where every channel has some expt channel with `nz >= model nz`; flag `ismatching` if some has `nz ==`.
3. On a change of `modelset_filter/camera/channel/zoom/nstacks` or number of `zstacks`: validate channels exist, zstacks/nstacks within range (`nstacks` defaults to `len(zstacks)`), then filter models by: name substring; channel (same count, each model channel matches a chosen one); `nstacks` equal; camera substring; zoom. None -> `NoMatches`. If map known and no `zstacks`, require `ismatching` (else `NeedsZstacks`). **First remaining in server order wins.**
4. Chosen experiment channel per model channel: the user's `channel`; else the candidate whose nz is closest to model nz; without metadata, the model's channel string itself.
5. With no filter change, `modelset` may only be changed to/from empty (`NoSilent`). Any change to these, `zstacks`, `url` resets the session.
6. `status`: asleep (no modelset) / awake / thinking (during segmentation, stays if aborted) / happy; `last_status_update`. The GUI reads these.
7. `E.set.babyBrain` copies channel map, refreshes details, copies config; `E.babySegment(copyconfig=true)` copies experiment config to each timelapse.

Current `baby-models` meta: channels `brightfield` / `phase`; cameras `EMCCD`, `sCMOS`, `orca-fire`. So `experiment_processing.m:11-16` (`mmsCMOS`, `mmEMCCD`, `{'CFP','YFP'}`) matches none of the current model sets (stale).

### 3.4 Image preparation (`babySegment.m`)
Parameters: `timepoints` ([] -> `timepointsToProcess`, else all), `traps` ([] -> all at first tp), `showGUI=true`, `keeperrors=false`, `keep_baprobs=false`, `assign_mothers=true`, `refine_outlines=true`, `with_volumes=true`, `verbose=false`. The script passes `refine_outlines=false` for mother machine.

Checks: not asleep; all channel names exist (case-insensitive); `len(nstacks)==len(zstacks)==nch`; raw images uint8 or uint16, same class for all channels; z depth (after `zstacks` subset) equals `nstacks`.

Per tp, per channel:
1. `returnSingleTimepoint(tp,ch,'stack')`: raw stack -> double -> `applyStandardImageTransformation`: (a) flat field `off + (img-off).*corr` (or `img.*corr`); (b) resize if `scaledImSize != rawImSize`; (c) `flipud`; (d) rotate `image_rotation` deg, bilinear, padded by `ceil(0.5*max(scaledImSize))` with the mean, then cropped by that margin; (e) offset `[x y]`: `out(r,c)=in(r+off_y, c+off_x)`, mean fill.
2. `round` then saturating cast to the raw class; select `zstacks`.
3. Per z slice `returnTrapsFromImage`: pad by `max(bbw,bbh)+100` with that **slice's mean**; crop `y=round(ycenter)`, `x=round(xcenter)` +- half sizes. No traps: whole image.
4. Batch is `[ntraps, rows, cols, Z]`; channels concatenated along Z in model channel order. All tps must have the same shape.

Wire encoding (`queue_image`): doubles must be in [0,1] and are scaled to uint16; uint8/16 pass unchanged (`bitdepth` 8/16). `dims=size(img)` (names say N,W,H,Z but are N,rows,cols,Z), bytes column-major; server does `np.frombuffer(...).reshape(dims,order='F')`. Net effect: **no transpose, no rescale**: pass `np.ndarray (N, H, W, Z)` of uint8/16 directly. `pixel_size` is `num2str(pixelSize)` parsed as JSON. Normalisation (`robust_norm`: quantiles .02/.5/.98, per trap stack; or per z if `input_norm_dw`) and resampling to the model pixel size happen inside `brain.morph_predict`; do not duplicate.

### 3.5 Request scheduling, sessions, errors
- New session per `babySegment` call (per position), so tracker state and labels restart at 1. Re-segmenting a subset of tps restarts labelling.
- Poll `/sessions` up to 100 x 0.5 s for `runner=='ready'`, then continue regardless.
- Pipeline for t=0..N: build batch t+1; fetch result t; queue t+1; store result t (CPU prep of the next tp overlaps inference).
- `assign_mothers` is sent **only with the last tp**; `cellMothers(traps,:)` is zeroed at the start.
- Queue or fetch error: warning, `cTimepoint(tp).server_error=true`, skip storage; no retry. Success sets `server_error=false` (if the field exists) and `timepointsProcessed(tp)=true`. An exception inside the server's `crawler.step` leaves the session 'pending' (later POSTs 403, GET 408), so in practice all later tps fail too. In-process: catch per tp; tracker states are only updated on success.
- Closing the progress window (`posOverviewGUI`) raises "terminated by user". `babyLogging.changeTimepoint` per tp; memory logged every 100.
- `E.babySegment(poses, copyconfig=true, ...)`: per position load, segment, save; sets `posSegmented` and `posTracked` true; logger protocol.

### 3.6 Output decoding and storage (`babySegment.m:223-398`)
`crawler.step` returns one dict per trap, same order as `traps`: `centres` [[row,col]] 0-based, `radii`, `angles` (rows toward cols: `row=r0+R cos(phi)`, `col=c0+R sin(phi)`), `cell_label`, `ellipse_dims`, optional `volumes`, `mother_assign`, `p_bud_assign`, `error`, `clogging`.
Matlab-only JSON normalisation (matrix vs cell, column vectors, struct vs cell) can be dropped.
- Cell is bad if radii/angles empty or NaN, or rasterisation throws.
- Outline: `cartesian_spline_from_radii` + `px_py_to_logical` if modelset starts `mm` or `ecoli_mothermachine`, else `get_outline_from_radii`. Port: use `brain.morph_segmenter.params.cartesian_spline` (true only for the two mm models today).
- `keeperrors`: keep bad cells with blank outline and `outline_error`; labels/ellipse/volumes unfiltered.
- Else drop bad cells: truncate `cell_label` to n, filter by good mask, any shortfall gets `max(label)+1...`; ellipse rows filtered and NaN-padded (all NaN if not n×2); volumes likewise. `clogging` is ignored; `error` is stored.
- `mother_assign` -> `cellMothers(trap, 1..len)` (index=daughter label, value=mother label, 0 none); errors are printed and swallowed.
- Only the fields present in the new `trapInf` are overwritten in the existing `trapInfo(trap)` (stale `ellipseDims/cellVolumes/error/baProbs` can survive).

## 4. Traps

### 4.1 Prediction image (`generateTrapLocationPredictionImage.m`)
`img` = max projection of template channel at tp; pad by `[bb_height bb_width]` with median; `P = mean_i normxcorr2(pos_i, img) - mean_j normxcorr2(neg_j, img)`; crop `[2*bbh : -2*bbh, 2*bbw : -2*bbw]` (same size as image, centre-aligned); 3×3 smoothing with `fspecial('disk',1)` = `[[.0251,.1453,.0251],[.1453,.3183,.1453],[.0251,.1453,.0251]]`, zero border.

### 4.2 Peak picking (`identifyTrapLocationsSingleTP.m`)
```
T0 = max(0.05, quantile(P, 0.95)); image_thresh = quantile(P,0.95); thresh=T0
B = 2*floor(1.2*[bbh,bbw])+1 zero block
while max(P) > thresh:
    peak = argmax (first in column-major order); stamp zeros B centred on it (clipped)
    record (x=col, y=row)
    if count(P>0) < numel(B): break
    thresh = max(nanmedian(maxima_so_far) - 2*iqr(maxima_so_far), image_thresh)   # 0.05 floor lost
```
`maxima_so_far` includes the next candidate. Docstring "0.65*max" is stale.
Refinement: for indices in `trapLocationsToCheck` (manually added trap) move to the max of P within +-`round([bbh,bbw]/3)` (out of image = -inf).
Signature `(tp, locations, toCheck='none', P=None)`: empty locations -> auto pick. Always **replaces `trapInfo` at that tp with blank templates** (cell data lost).

Manual editing (`@cTrapSelectDisplay/addRemoveTraps.m`): left click adds + refines that one; right click removes nearest. Display: trap boxes brightened ×1.5, then min-max; exclusion zones drawn red.

### 4.3 Drift tracking (`trackTrapsThroughTime.m`)
Defaults: tps=`timepointsToProcess`, `preserve_trap_info=false`, `image_reset_time=80`, `huge_move=[bbw/2, bbh/2]` (no sizes: `imSize/4`), `image_frac=0.8`.
```
crop: b = floor(size*(1-0.8)); im[b1-1 : end-b1, b2-1 : end-b2] (0-based); F = fft2(im/mean(im))
ref = tps[0]; acc=(0,0)
for tp in tps[1:]:
    CC = ifft2(Fref*conj(Fnew)).real; (r,c)=argmax (0-based)
    shift_r = r - m if r+1 > m//2 else r     # same for c with n
    if |shift_c - acc_c| > huge_move[0]: shift_c = acc_c   (same for r with huge_move[1])
    acc = shift
    loc[tp] = loc[ref] - shift, clipped x to [1, imW], y to [1, imH]
    if (tp - tps[0] + 1) % image_reset_time == 0 or |acc_r|>bb_height or |acc_c|>bb_width:
        ref = tp; Fref = Fnew; acc = 0
```
Whole-pixel only. `trapInfo` replaced with blank templates unless `preserve_trap_info` (then only filled if missing/empty, likewise locations). No traps: location (0,0) and one blank trapInfo per tp.

`E.trackTrapsInTime(poses, first_tp, last_tp, ...)`: first='Timepoints' means `last_tp` is an explicit list; extra args pass through; sets `posTrapsTracked`. Script passes `preserve=[], reset=200, huge_move=[150,150]` for thin MM traps.

### 4.4 Experiment trap selection (`identifyTrapsTimelapses.m`)
Args: positions, `TrackFirstTimepoint` (dialog if empty), `ClearTrapInfo` (default `clearOldTrapInfo`), `trapChannel`. Exclusion zones `[x y w h]` from template size: `xb=round(w/3), yb=round(h/3)`: top `[1,1,W-1,yb]`, left `[1,1,xb,H-1]`, right `[W-xb,1,xb-1,H-1]`, bottom `[1,H-yb,W-1,yb-1]`. Per position: optionally `clearTrapInfo` (resets locations, trapInfo, processed flags and position status), open trap selection GUI at first tp, wait. For the first position with tracking: track through time, drift = `mode(last - first)` per axis, add zones of width `|drift|+xb` / `+yb` on the side traps drift toward (sign-dependent, exact rects at `:317-337`), remove traps inside them. Save.

GUI auto-removal keeps traps that pre-existed; inside zone test is inclusive.

## 5. Cell tracking and lineage

Which are reachable: only `E.mmRetrackCells` (script) and `T.autoSelectLineages` (GUI button, `InitialiseControls.m:952`). `trackCells*`, `selectCellsToPlotAutomatic`, `selectTPToProcess` have no callers outside their own wrappers (command-line API). Normal yeast tracking is BABY's.

### 5.1 `trackCells(thresh)` (distance; dialog default 5) - **broken**
Calls `cTimelapse.alternativeDist`, which does not exist (`trackCells.m:131`; grep confirms). Intended: feature `[x, y, radius]`; per trap greedy min of D(prev,cur) `< thresh` inheriting labels; still unlabelled cells try tp-2 with `< 0.8*thresh`; then "mother" override from `findMotherIndex` (cell at mother position at t-1 or t-2 passes its label if unused); rest get `trapMaxCell+1...`; first tp labels `1..n`; stores `cTimepoint(1).trapMaxCell`. Recommend not porting.

`findMotherIndex` (only used by trackCells): trap centre(t) = `smooth(nanmedian(cell x|y per tp), N/2,'rlowess')`, one value shared by all traps; mother = nearest cell if `< ceil(bb_height/4)`, else 0. A `'refined_trap'` variant (mean of trap pixels, x offset -3) is unused.

### 5.2 `trackCellsOverlap(thresh)` (dialog default 0.5)
First tp labels `1..n`. Later: IoU of hole-filled outlines, previous processed tp (rows) × current (cols); repeat n_cur times: global max; if `> thresh` inherit label, zero row and column. Unmatched: `trapMaxCell+1...`. Stores `trapMaxCell` in `cTimepoint(1)`. No mothers, no look-back. Wrapper `E.trackCellsOverlap(poses=segmented, thresh)` sets `posTracked`.

### 5.3 `trackCellsOverlapDivide(timepoints, traps, overwrite=false)` (IoU with merge/division handling)
Defaults: processed tps in `timepointsToProcess`; all traps; `look_back_tps=4`. Zeroes `cellMothers(trap,:)`; `mergedMDs=0`. If `overwrite` false and first tp has one label per cell, keep them and set `max_label`.
Per tp: masks = filled outlines; `cellLabels=0`. For back = 1..4 (when available):
- paint previous masks into an index image; for each cell with `cellLabels<=0`, overlapping previous cells' IoUs, sorted descending.
- if 2nd IoU > 0.1 and the two best labels are a mother-daughter pair in `cellMothers`: assign the **mother** label, `mergedMDs[mother]=daughter`, next cell. (The code assigns `bestlbls(2)` when `cellMothers(bestlbls(1))==bestlbls(2)`, i.e. the mother.)
- else best IoU `>0.5`: label; `>0.1`: tentative (negative label); else nothing.
- any |label| claimed by exactly 2 cells (tentative included) = division: mother = smaller centre y (top of image), keeps label; other gets `mergedMDs[m]` (then cleared) or a new label; `cellMothers(daughter)=mother`.
- reset negative labels to 0 (inside the look-back loop).
Remaining zeros get new labels. Stored uint16. `E.trackCellsOverlapDivide` sets `posTrapsTracked` (wrong flag; should be `posTracked`).

### 5.4 `mmRetrackCells` (mother machine; keep, port faithfully)
Args: `(timepoints, traps, overwritefirst=false, inverted=false, gr_init=0.02, 'tol'=[0.2,2], 'min_area'=50, 'max_gr'=0.5, 'Nlag'=20, 'ythresh'=[0,inf], 'phasethresh'=[])`. `min_area` is rescaled `×0.065/pixelSize` (linear, not squared). Script uses `([],[],[],true,true,0)` for inverted traps.
Setup: `new_lbl = 1 + max label` over tps not being retracked (plus first tp unless overwritefirst); zero `cellMothers(trap,new_lbl:end)`. Traps run in `parfor`. With `phasethresh`: mean phase intensity per filled cell from `returnTrapsTimepoint` (channel = brain channel).

Features (largest region of filled outline): `y` = centroid row (1-based), `area`, `L` = MajorAxisLength, bbox `lb=BoundingBox(2)` (= top row - 0.5), `ub=lb+height`. Inverted: `y=-y`, `ub=-BB(2)`, `lb=-(BB(2)+BB(4))`. Empty: y=lb=ub=inf, area=L=0.
Debris: `area<min_area` OR (normal) `lb>yt2 or ub<yt1` (inverted) `-ub>yt2 or -lb<yt1` OR `phasemean>phasethresh`.
Order: descending `y` (bottom-most first = mother; inverted: top first), debris removed.
State: `l` lengths, `lb`, `ub`, `lb0` (= first cell's ub), `gr` (all gr_init), `lbl`, `merge_err`=0, debris labels/ylocs. First tp: existing labels, or (overwritefirst) new labels in y order then debris.

Per later tp (empty non-debris list: every outline gets a new label, state untouched):
```
Ns=len(l), Nt=len(cur), Nmax=Ns+Nt
W = [ [l, inf...], [cur_L, inf...] ]  (Nmax×2); gr = min(gr,max_gr); g = [gr, inf...]
ltm = ln(tol2/tol1)/2; ltb = ltm - ln(tol2)         # accept  ln(tol1) < err < ln(tol2)
proposal (Nmax×4): [src group per row, tgt group per row, src flag, tgt flag]; init [i,i,1,1]; flag 0 = appear/disappear
beam search r = 1..Nmax, width 10:
  for each parent: si = first row of src group r, ti = first row of tgt group r
    "appear" child (ti exists, <=Nt): shift src column down one row from si (NaN at end); tgt flag[ti]=0
    "disappear" child (si exists, <=Ns): shift tgt column up from ti similarly; src flag[si]=0
    if si,ti both valid: zero W1 above si and W2 above ti
        err[i,1] = ln(cumsum W1)[i] + g[i]  - ln W2[ti]     # sources si..i -> one target
        err[i,2] = ln(cumsum W2)[i] - gr[si]- ln W1[si]     # one source -> targets ti..i
        candidates (i,col) with |err+ltb|<ltm, ordered by |err|, i >= [si,ti][col], excluding the duplicate 1:1 (ti,2)
        each child: column col rows rInds[col]..i all take group r, later groups shift down
    else keep parent plus the fixed children
  score child: per group k<=r: |ln Σ(exp(g)·W1 over src k) - ln Σ(W2 over tgt k)|
        groups with appear/disappear = ltm; last cell's appear/disappear = 0.5·ltm; score = mean of finite
  keep 10 lowest
```
Apply best proposal, for each group r: 1->1 inherit label, `gr'=(Nlag*gr+max(Δln L,0))/(Nlag+1)`, carry merge_err; 1->2 first target inherits, second gets `merge_err` label if set else new label with `mothers[new]=old`, gr from summed lengths; 2->1 take first label, remember second in `merge_err`, keep gr; otherwise new labels, gr = mean (or gr_init). Debris matched greedily to nearest previous debris y (else new). Any unlabelled -> new. `lb0=(Nlag*lb0+ub[0])/(Nlag+1)`; NaN gr -> gr_init. The exact array shifting is at `mmRetrackCells.m:291-425`: port line by line and test against Matlab output. A neighbour-separation weight `Wn` is computed but unused.
`E.mmRetrackCells(poses, args...)`: clears then sets `posTracked`.

### 5.5 `assignMothers(traps, mintps=3)` (offline, needs `baProbs`)
Drop labels present in < mintps tps. Over tps (restricted to kept labels, P=baProbs, row mother col daughter):
`isM[m]=max(isM[m], Σ_d P[m,d])`; `isD[d]=max(isD[d], max_m P[m,d])`; then `cum[m,d] += P[m,d]*(1-isM[d])`.
`mother(d) = argmax_m softmax(cum)[:,d]` (= argmax cum, ties -> lowest label) for `isD[d]>0.5`; `cellMothers(traps,:)` zeroed first.

### 5.6 `babyExtractLineage` -> `assignMothers` + `extractMotherDaughterArea`
`E.babyExtractLineage(poses=all, assign=true, mintps=[], calcEllipse=[])`; per position, save.
Cell list: existing `extractedData.trapNum/cellNum`, else nonzeros of `cellsToPlot` sorted by trap (stable). Arrays are ncells × **actual tp index** (up to last processed): `area`, `daughterArea` (int16, -1 = cell absent), `daughterLabel` (uint16), `births` (sparse bool), `mothers` (mother label of each listed cell), `ellipseMajor/Minor`, `daughterEllipse*`, `volume`, `daughterVolume` (stored only if any nonzero).
Per cell, per tp where present: area = filled outline pixel count; when a not-yet-consumed daughter (from cellMothers) first appears, it becomes current daughter and `births=true`; `dArea` = its area, carried forward while it is absent (label 0). Ellipse: `regionprops` if calcEllipse else `ellipseDims`; volumes from `cellVolumes` when length matches labels.

### 5.7 `automaticSelectCells(params)` and wrappers
| param | default |
|---|---|
| fraction / duration | 0.8 / 5 |
| framesToCheck (seen by) / framesToCheckEnd (present after) | last processed tp / first processed tp |
| maximumNumberOfCells / includeDaughters | inf / false |
Prompted by input dialog if no params. Label selected if (count >= fraction×nProcessed OR count >= duration) AND seen at some tp <= framesToCheck AND at some tp >= framesToCheckEnd. Cap is cumulative over traps (lowest labels first); daughters added after the cap. Result: dense `cellsToPlot` nTraps×5000.
`E.selectCellsToPlotAutomatic(poses=tracked, params)`: params from `cellAutoSelectParams`, else `selectCellSelectParamsGUI` (**does not exist**); `params.anyInLineage` -> `autoSelectLineages`. Decrements the cap across positions.
`T.autoSelectLineages(traps)`: pad `cellsToPlot`/`cellMothers` to same width; select every cell with a mother, plus every mother. `E.` version loops positions and copies to `E.cellsToPlot{i}`.

### 5.8 `selectTPToProcess(positions=all, tps)`
Dialog (start/end, defaults current range or 1..n of last position) if `tps` empty. Sets `timepointsToProcess` on E and each T; `timepointsProcessed` resized to endTP, false outside the range; saves; waitbar.

## 6. Helpers

| Function | Behaviour |
|---|---|
| `isTracked(tps)` | all tps have non-empty `trapLocations` (traps tracked, not cells) |
| `removeCell(tp,trap,idx)` | delete cell and its label; last cell -> blank trapInfo; does not prune `ellipseDims/cellVolumes/baProbs` |
| `returnCellCentres` / `...Absolute` | n×2 [x y] in trap / `+ round(trapCentre) - [bbw bbh] - 1` |
| `returnCellLabel`, `returnMaxCellLabel(traps,tps)` | labels; per-trap max (0 if none) |
| `ReturnNearestCellCentre(tp,trap,[x y],thresh=inf)` | index of nearest centre or [] |
| `returnTrapCentre(traps,tp)` | rounded [x y] rows; (0,0) without traps |
| `returnTrapsTimepoint(traps,tp,ch,type='max')` | crops, padded with **1.2×mean** (segmentation uses mean) |
| `returnTrapsFromImage(img,tp,traps,pad=mean; 0 for logical)` | crops from full image, or from a horizontal strip if `rows==2bbh+1` |
| `returnSingleTrapTimepoint`, `returnTrapsTimelapse` | thin wrappers (4-D H×W×T×trap; unused) |
| `returnWholeTrapImage(outline,tp,traps)` | paint per-trap outline into full frame (used by GUI position view) |
| `GetSubStack/PutSubStack` | centred crop/paste with clipping; `get_cell_image` wraps (default pad median) |
| `min_max_normalise` | `(x-min)/max` if max>0 |

## 7. Outline maths vs `morph_thresh_seg.py` / `segmentation.py`

Angle convention: Python `row=r0+R cos(phi), col=c0+R sin(phi)`; Matlab `x=cx+R cos(th), y=cy+R sin(th)` with `th=pi/2-phi`, `centre=(col+1,row+1)`. **Same geometry.** Python knot angles lie about [-pi,pi), so stored `th` is in about (-pi/2, 3pi/2], unwrapped.

| Aspect | Matlab | Python | Same? |
|---|---|---|---|
| Radial spline | `splinefit(..,'p')` cubic, breaks=data -> periodic interpolating cubic in angle | `splrep(per=True)` | yes (mathematically) |
| Cartesian spline | x,y periodic cubics in `linspace(0,2pi,K+1)`, knots in given order | `eval_cartesian_spline` | yes |
| Radial sampling | `th0 : 0.33/max(R) : th0+2pi` | `linspace(0,2pi,round(2.5*perimeter_of_knot_polygon))` | **no**: see measured result below |
| Cartesian sampling | `round(2.5*perimeter)` | same | yes |
| Rounding | half away from zero on 1-based coords | `np.round` half-even on 0-based | ties only |
| Clipping | to [1,size] | to [0,size-1] | yes |
| Raster | `false(H,W)`, set `(py,px)` | `im[rr,cc]` | yes |
| Fill | `imfill(...,'holes')` | `binary_fill_holes` default | yes |

**Measured** (300 random 4/6/8-knot outlines, Matlab helpers run in Octave 8.4 against the `baby` functions): the cartesian variant is
pixel-identical in 300/300. The radial variant is identical in only 2/300 with `draw_radial` as it stands (median 7% of edge pixels differ;
filled-mask IoU median 0.994, min 0.953; mean area bias -0.4%). Evaluating `eval_radial_spline` with the Matlab step
(`0.33/max(R)` from the first sorted knot) and half-up rounding is identical in 300/300, so sampling is the only cause.

Use `baby.segmentation.draw_radial(radii, phi, (row0,col0), shape, cartesian_spline)` (or request `with_edgemasks=True`), storing Python-convention values. For imported Matlab data: `phi = pi/2 - cellAngle`, `centre0 = (y-1, x-1)`. Note that stored single-precision knots regenerate outlines that may differ by a pixel from the stored `segmented`; keep the stored mask.

Other helpers (GUI editing):
- `get_radii_from_radii(newAngles,R,angles)`: evaluate radial spline at new angles. `eval_cartesian_spline_from_radii(a,R,angles,center)`: evaluate x,y at *parametric* a mod 2pi. GUI then takes `hypot` and treats a as the true angle (`InitialiseControls.m:786-789`), an approximation.
- `get_points_from_radii`: N equally spaced rounded points from 0 (unused).
- `edit_radii_from_point(pt,centre,R,angles)`: `r,a=xy_to_radial(dx,dy)` (a in [0,2pi)); replace radius of knot nearest in `|angles ∪ {2pi} - a|` (index K+1 wraps to 1). No angle wrapping: wrong knot for negative stored angles.
- GUI `setContourParams` (`babyGUI.m:~1060-1100`): re-rasterise with the "Use cartesian spline" checkbox (default **off**, even for mm data), set centre/radii/angles/mean radius.

## 8. Existing equivalents in `baby`

| Matlab | `baby` | Difference |
|---|---|---|
| queue/get_segmentation | `BabyCrawler.step` | none besides 3.6 transforms |
| config -> model selection | `modelsets.meta/ids/get` | **no** channel/camera/zoom/z filtering: port 3.3 |
| outline/spline helpers | `draw_radial`, `eval_radial_spline`, `eval_cartesian_spline` | sampling; no single-radius edit |
| babySegment tracking, mothers | `tracker.core.MasterTracker` | learned model, greedy assignment, isbud>0.5 and lifetime>=3, self excluded |
| `assignMothers` | same accumulation (`ba_cum`, `p_is_mother`, `p_was_bud`) | Matlab: argmax per daughter, mintps on all cells, no self exclusion |
| `mmRetrackCells` | `MMTracker` | **very different** (absolute tol 20, growth 0.1, simple balance, no beam search/debris/merge) |
| `trackCellsOverlap*` | none (a `step_trackers` replay over saved masks is an alternative, not equivalent) | port |
| trap detection/tracking | none seen in the modules inspected | port (`skimage.feature.match_template(pad_input=True)`, `skimage.registration.phase_cross_correlation(normalization=None)`; verify numerically) |
| cell volume | `volume.conical` (via `with_volumes`) | edited cells are not recomputed |

## 9. Interactions
`experiment_processing.m` order: init GUI -> `identifyTrapsTimelapses([],false)` -> `trackTrapsInTime` -> brain config (`map_channel`, `config.camera/channel`) -> extraction params (`extractCellDataMotherMachine`) -> `babySegment(refine_outlines=false)` -> `mmRetrackCells` (twice; second is inverted and is meant only for inverted traps) -> `babyGUI` -> `extractCellInformation` -> `babyExtractLineage(poses,false,[],true)` -> `chamberMap`, `compileChambers`. Remaining sections: load, inspect, copy, repair root folders.
Callers: `cTrapSelectDisplay` -> trap identification; `babyGUI/EditTracking` -> `removeCell`, `ReturnNearestCellCentre`, `returnMaxCellLabel`, `edit_radii_from_point`, `get_radii_from_radii`; `refreshPosImage` -> `returnWholeTrapImage`; `createTimelapsePositions` -> `trackTrapsInTime`.

## 10. Defects, dead code, Matlab-only workarounds

| Where | Issue |
|---|---|
| `trackCells.m:131` | missing `alternativeDist`; method cannot run |
| `selectCellsToPlotAutomatic.m:10` | missing `selectCellSelectParamsGUI` |
| `removeCell.m:37`, `returnSingleTimepointRaw.m:91` | missing `parse_struct`, `selectGUIWithWait` |
| `identifyTrapLocationsSingleTP.m:106-124` | break after the first peak returns `[]` |
| `:144-145` | nonsensical unreachable branch |
| `identifyExcludedTraps.m:25-46` | indices of the filtered list are applied to the unfiltered list: wrong traps removed when pre-existing traps are given |
| `identifyTrapsTimelapses.m:284` | `ClearTrapInfo(i)` should be indexed by position |
| `returnWholeTrapImage.m:301-302` | `trap=traps(trapi)` double indexing (breaks for trap subsets) |
| `babySegment.m:329-364` | all cells bad -> `cellsPresent` true with placeholder cell; `baProbs` not filtered with bad cells; stale fields survive |
| `babySegment` + lineage | `keep_baprobs` defaults false, so `babyExtractLineage(assign=true)` fails ("not segmented with baby") |
| `baby/brain_util.py:_track` + `tracker/core.py:norm_feats` | MasterTracker `ellipse_dims` are px **divided** by model pixel_size (neither px nor µm), and not rescaled by `_rescale_output`; MMTracker returns px. Upstream bug; affects `ellipseDims` unless recomputed |
| `extractMotherDaughterArea.m:115` | writes daughter major twice; minor never set |
| `:76` | a daughter label in cellMothers but absent from all tps indexes 0 -> error |
| `applyStandardImageTransformation.m:31` | resizes whole stack into each slice (fails for z-stacks) |
| `trackCellsOverlapDivide.m` | empty traps (placeholder cell) consume new labels; `cellLabel=[]` at first tp makes `max_label=[]` (inferred) |
| `E.autoSelectLineages`, `E.selectCellsToPlotAutomatic` | store `cellsToPlot{i}` by loop index, not position |
| `edit_radii_from_point` | angle wrap (section 7) |
| Matlab-only | multipart/ISO-8859-1 construction, JSON shape normalisation, session polling, `nargchk` warning, `loadobj/saveobj`, try/`b=1` debug code, `trapInfom*` shuffling |

## 11. Open questions
1. Keep `trackCells` (needs a definition of `alternativeDist`), `trackCellsOverlap*` and the threshold dialogs in the port, or drop command-line-only features?
2. Should imported/new data keep Matlab's `[x,y]` 1-based convention or Python's (row,col) 0-based (recommended, convert on import)?
3. Fix the ellipse-unit bug upstream, and how to treat existing data?
4. Are `FRET`/`mmEMCCD` model names in old experiments needed for migration?
5. Should labels continue (not restart) when re-segmenting a tp subset?

## 12. Porting notes (suggestions)
- Replace BabyBrain by a small `ModelSelector` (filtering of 3.3 over `modelsets.meta()`) plus a `BabyCrawler` per position run in a `QThread` with a cancel flag; cache loaded brains; drop url/version/session.
- Keep batch layout (traps, H, W, Z), per-slice mean padding, and the round/saturate step so results match.
- Store outputs in Python convention in h5py: per (tp, trap) table of label, centre(row,col), radii, phi, edge mask (or coords), ellipse, volume, error; `mother` per (trap,label).
- Recompute `cellVolumes`/ellipses after manual edits or mark them stale.
- Golden tests from Matlab for trap detection, drift, `mmRetrackCells`, overlap-divide and outline rasterisation.
