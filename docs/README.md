# baby-gui documentation

Survey of the Matlab code and the plan for porting it to Python/Qt inside the
[baby](https://github.com/julianpietsch/baby) repository.

- **[Migration plan](migration-plan.md)** - start here
- Component specifications (what the Matlab does today)
  1. [Data model and serialisation](components/01-data-model-and-serialisation.md)
  2. [Segmentation, traps and tracking](components/02-segmentation-traps-tracking.md)
  3. [Extraction, growth rates and export](components/03-extraction-growth-export.md)
  4. [Image I/O, cache and OMERO](components/04-image-io-cache-omero.md)
  5. [Curation GUI](components/05-curation-gui.md)
  6. [Creation GUI, dialogs, logging, script-only steps](components/06-creation-gui-dialogs-logging.md)

The component documents were written from a static reading of the code (no Matlab was available), so
statements marked "inferred" have not been run. The plan's section 1 lists what was actually tested.
Where a component document's porting suggestions differ from the plan, the plan takes precedence.
