# Reproducibility Workflow Guide

Practical, step-by-step instructions for publishing this package on GitHub,
archiving it on Zenodo with a citable DOI, maintaining version control, and
citing it in a manuscript. Written for researchers who may not have done this
before.

---

## 1. Prepare the repository for GitHub

1. Add a `LICENSE` file. Common choices for a reproducibility package:
   - Code: MIT or Apache-2.0
   - Data/tables: CC-BY-4.0
   (Zenodo will read and display whatever license you choose; GitHub also
   surfaces it automatically if named `LICENSE` at the repo root.)
2. Add a `.gitignore` for common junk (`__pycache__/`, `.DS_Store`, `*.pyc`).
3. Confirm no raw or restricted data is present (`raw_inputs/` should not exist
   in the repository you push -- it is a local-only folder each user creates).
4. Double-check file sizes: GitHub blocks files >100MB and warns above 50MB.
   Everything shipped in this package is well under that limit; if you add raw
   data later, use Git LFS or keep it out of the repo entirely (as done here).

## 2. Create the GitHub repository

```bash
cd AMR_FAERS_Integration_Framework
git init
git add .
git commit -m "Initial reproducibility package release"
git branch -M main
git remote add origin https://github.com/<your-org-or-username>/AMR_FAERS_Integration_Framework.git
git push -u origin main
```

Then, on GitHub:
- Add a short repository description and topics (e.g. `antimicrobial-resistance`,
  `pharmacovigilance`, `faers`, `reproducibility`).
- Under **Settings > General**, confirm the default branch is `main`.

## 3. Create a versioned GitHub Release (required before Zenodo archiving)

1. On GitHub, go to **Releases > Draft a new release**.
2. Create a new tag, e.g. `v1.0.0` (use [Semantic Versioning](https://semver.org/):
   MAJOR.MINOR.PATCH -- increment MAJOR for breaking changes to the analysis,
   MINOR for added analyses, PATCH for bug fixes / documentation-only changes).
3. Title: `v1.0.0 - Initial reproducibility package`.
4. In the description, summarise what's included (link back to `README.md`) and
   list any corrections since the last version (see `VALIDATION_NOTES.md` for a
   template of the kind of detail to include).
5. Publish the release. This tagged snapshot is what Zenodo will archive.

## 4. Archive the release on Zenodo and obtain a DOI

1. Go to https://zenodo.org and log in (you can sign in with your GitHub account).
2. Go to **Account Settings > GitHub**, and toggle ON the switch next to
   `AMR_FAERS_Integration_Framework`. (If the repository doesn't appear, click
   "Sync now".)
3. Go back to GitHub and create the release as described in Section 3 (Zenodo
   only archives repositories *at the moment a GitHub release is published* --
   toggling the switch alone does not create an archive).
4. Within a few minutes, Zenodo will automatically create a new archived
   "upload" corresponding to your GitHub release, and mint a **version DOI**
   (e.g. `10.5281/zenodo.1234567`) plus a **concept DOI** that always resolves
   to the *latest* version (e.g. `10.5281/zenodo.1234566`).
5. On the Zenodo record page, fill in / verify the metadata Zenodo pre-fills
   from your repository (title, authors/ORCID, description, keywords, related
   identifiers). Add:
   - **Related identifiers**: link to the manuscript's DOI once published
     (relation: "IsSupplementTo"), and to the GitHub repository itself
     (relation: "IsIdenticalTo").
   - **License**: should match your `LICENSE` file.
6. Click **Publish** on the Zenodo record (draft records can be edited freely;
   once published, the version's files are frozen, though you can always
   publish a new version later).

### Add a Zenodo DOI badge to your README
After the first archived version exists, Zenodo gives you a Markdown badge
(from the **concept DOI**, so it always points to the latest version):

```markdown
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)
```

Paste this near the top of `README.md` and commit/push the change (this does
not require a new release -- badge updates can go directly to `main`).

## 5. Citing the repository

### In a manuscript
Cite the **version-specific DOI** for the exact code/data version the paper's
results were generated from (not the concept DOI), so readers can retrieve the
precise artefact used:

> [Author names]. (2026). AMR_FAERS_Integration_Framework (v1.0.0) [Data set
> and code]. Zenodo. https://doi.org/10.5281/zenodo.XXXXXXX

In-text (example, Vancouver style):
> Analysis code and derived data are available at Zenodo (DOI:
> 10.5281/zenodo.XXXXXXX) [21].

### Citation File Format (optional but recommended)
Add a `CITATION.cff` file at the repository root so GitHub auto-generates a
"Cite this repository" button:

```yaml
cff-version: 1.2.0
title: AMR_FAERS_Integration_Framework
message: "If you use this software or data, please cite it as below."
type: software
authors:
  - family-names: "<Surname>"
    given-names: "<Given name>"
    orcid: "https://orcid.org/0000-0000-0000-0000"
version: 1.0.0
doi: 10.5281/zenodo.XXXXXXX
date-released: 2026-07-25
url: "https://github.com/<your-org>/AMR_FAERS_Integration_Framework"
```

## 6. Maintaining version control going forward

- **Bug fixes / documentation** (e.g. the AWaRe-merge fix documented in
  `VALIDATION_NOTES.md`): patch release, e.g. `v1.0.1`.
- **New analyses added** (e.g. extending the MBRF to a new pathogen, per the
  manuscript's Future Applications section): minor release, `v1.1.0`.
- **Changes that alter previously published results**: major release, `v2.0.0`,
  with a clear changelog entry explaining what changed and why (follow the
  `VALIDATION_NOTES.md` format: root cause, what was corrected, whether
  conclusions changed).
- Tag every release in Git (`git tag -a v1.1.0 -m "..."`) and publish a
  corresponding GitHub Release each time -- Zenodo will automatically archive
  each one as a new version under the same concept DOI, preserving all prior
  versions permanently.
- Never delete or force-push over a published, Zenodo-archived tag: Zenodo
  archives are permanent by design (this is the point of a DOI), so treat
  every tagged release as immutable once pushed.

## 7. Quick checklist before your first public release

- [ ] `raw_inputs/` is not present in the repository (confirm with `git status`)
- [ ] `LICENSE` file added
- [ ] `README.md` Section 13 (Contact/Maintainers) filled in
- [ ] All 13 scripts re-run successfully on a clean clone (see `VALIDATION_NOTES.md`
      for the validation method used during packaging -- repeat it yourself)
- [ ] GitHub repository created, described, tagged `v1.0.0`
- [ ] Zenodo GitHub integration enabled *before* publishing the release
- [ ] Zenodo record metadata completed and published
- [ ] DOI badge added to `README.md`
- [ ] `CITATION.cff` added
