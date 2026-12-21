# Patent PDFs for activity-table extraction

Drop a patent **PDF** in this folder to let the *Patent warhead scan* workflow
extract its per-example biological-activity table (`--pdf`). The patent's
plain-text feed usually drops that table (it's a page image, or its layout is lost
on linearisation), so the PDF is the way to recover it.

## Add one from your browser (no git needed)

1. In GitHub, open this `patents/` folder → **Add file ▸ Upload files**.
2. Drag the PDF in and commit. (The web uploader allows files up to **25 MB**; for
   larger PDFs use `git`/Git LFS or paste a direct URL instead — see below.)
3. Go to **Actions ▸ Patent warhead scan ▸ Run workflow**, enter the patent
   number, and either name the file in the **pdf** box or leave it blank to
   auto-match a file here by the patent number. Tick **reconstruct** to also merge
   the activity onto rebuilt structures.

The run's `patent-warhead-scan` artifact then includes `activity_<patent>.csv`,
the cropped `tables_<patent>/*.png`, and (with reconstruct) the activity in the
`reconstructions.{csv,sdf,xlsx,html}`.

## Alternatives to committing a file

- **Direct URL:** paste a direct-download PDF link into the workflow's **pdf**
  box; the job fetches it. (Note: WO/PCT applications are generally *not* openly
  downloadable — Google doesn't mirror them and Patentscope blocks bots — so a URL
  works mainly for US-grant PDFs or a file you host yourself.)
- **Run locally:** `python -m e3miner.patent_scan <PN> --pdf <file.pdf> --reconstruct -o out`.

## Naming

Name the file so the patent number appears in it (e.g. `WO2026215237A1.pdf`); that
is what blank-box auto-matching keys on. These PDFs are large and committed only
for convenience — delete ones you no longer need.
