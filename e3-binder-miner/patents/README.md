# Patent PDFs for activity-table extraction

Drop a patent **PDF** in this folder to let the *Patent warhead scan* workflow
extract its per-example biological-activity table (`--pdf`). The patent's
plain-text feed usually drops that table (it's a page image, or its layout is lost
on linearisation), so the PDF is the way to recover it.

## Add one from your browser (no git needed)

1. In GitHub, open this `patents/` folder → **Add file ▸ Upload files**.
2. Drag the PDF in and commit. (The web uploader allows files up to **25 MB**; for
   larger PDFs use `git`/Git LFS, or paste a direct URL at run time — see below.)
3. **That's it — committing a PDF here auto-starts the scan** (full reconstruction
   included) under **Actions ▸ Patent warhead scan**. Open the latest run to watch
   it; its **job summary** shows the results inline, and the `patent-warhead-scan`
   artifact holds the files.

## Which boxes do I tick?

**For a normal upload: none.** Committing a PDF here starts the full scan on its own
— structures rebuilt and checked against the patent's reported masses, activity
tables read. You don't touch any checkbox.

Checkboxes appear **only** if you start a scan yourself with **Actions ▸ Patent
warhead scan ▸ Run workflow**. In plain terms:

| Box | Leave it… | What it does |
| --- | --- | --- |
| **reconstruct** | **ticked** (the default) | Rebuilds each example's structure and verifies it against the patent's reported mass. Untick only for a quick text-only warhead check. |
| **recognise_structures** | **unticked** (the default) | Reads compounds the patent shows *only as drawings* (the DECIMER recogniser). Slower, with a large one-time download. Tick it only if a normal scan missed compounds that appear as pictures. |

So the simple rule: **upload a PDF → you're done.** Only reach for *Run workflow* to
re-scan a selection, or to tick *recognise_structures* for a patent that draws its
compounds instead of naming them.

Every auto-run scans **every** PDF in this folder. To scan just a selection (or to
re-run without changing files), use **Actions ▸ Patent warhead scan ▸ Run
workflow** and type specific numbers in *patents* (blank = all). Each run's job
summary opens with a run-mode note and a *"Patent PDFs available in `patents/`"*
list, so you can see how it ran and what is here without opening files.

The run's `patent-warhead-scan` artifact includes `activity_<patent>.csv`, the
cropped `tables_<patent>/*.png`, and (with reconstruct) the activity folded into
`reconstructions.{csv,sdf,xlsx,html}`.

## Naming

Name the file so the patent number shows (e.g. `WO2026215237A1.pdf`); a messy
prefix is fine (`…-WO2026215237A1_almirall.pdf` still resolves). Files with no
recognisable number are ignored. These PDFs are large and committed only for
convenience — delete ones you no longer need.

## Markush / variable-group tables (examples defined only in a table)

Some patents give a handful of examples not as named paragraphs but as rows of a
Markush table — a shared core drawn once, with only a variable group (e.g. `Y1`,
`R1`) and the reported `[M+H]+` per row. The scanner reconstructs these by grafting
candidate fragments onto the patent's scaffold and keeping the one whose mass matches
(it refuses to guess when two candidates share a mass).

To register a patent's scaffold **as data, with no code change**, copy
`markush_series.example.json` to `markush_series.json` in this folder and edit it; a
scan loads it automatically (or set `$E3MINER_MARKUSH_SERIES` to a path). Each entry
carries the whole-molecule `template` name with a `{Y1}` slot, the constant `fixed`
groups, and per-example `assignments` naming the fragment in each row. The file's
`_schema` block documents every field.

Note: the scaffold is authored once from a fully-named reference example. The varied
position is defined by the patent's *core drawing* (an image), so it can't be
inferred automatically without structure-image recognition — this config is how you
supply it. New linker fragments can be added inline via the optional `library` list.

## Alternatives

- **Direct URL:** put the patent number in *patents* and a direct-download link in
  *pdf_url*; the job fetches it into this folder. (WO/PCT applications are
  generally *not* openly downloadable, so a URL works mainly for US-grant PDFs or a
  file you host yourself.)
- **Run locally:** `python -m e3miner.patent_scan --pdf-dir patents --reconstruct -o out`
  (scans this whole folder), or `... <PN> --pdf <file.pdf> ...` for one file.
