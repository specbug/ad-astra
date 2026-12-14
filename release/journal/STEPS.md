# TIC 402710280.01: what to do, in order

## 1. Zenodo data record version 4: published; add one note

Published as 10.5281/zenodo.23553448 (md5 2d64942bb2af548adef4e9c786248d22). Its manuscript copy is a
pre-submission snapshot, so open the record → **Edit** → append the note at the end of
`1_zenodo_data_v4/zenodo_v4_data.md` to the description → **Publish**. This edits metadata only and creates no new
version; do not upload files. The pre-registration (10.5281/zenodo.23390325) is never changed.

## 2. AJ submission at https://aas.msubmit.net: done

Submitted 2026 October 22; manuscript AAS82673, Lead Editor Michael Endl (michael.endl@aas.org). Quote the
manuscript number in all correspondence, which goes to the editor until the paper is accepted or resolved.


Do this before step 3: the arXiv comment and the Zenodo preprint description say "submitted to AJ".
Field by field in `4_aj_form/SUBMISSION_DETAILS.md`. In short:

1. Account: link ORCID; enter your full postal address in the profile (not shown in the paper).
2. Journal **AJ**; corridor **The Solar System, Exoplanets, and Astrobiology**.
3. Upload every file in `3_aj_upload_files/` and `tic402710280_AJ.pdf` (the compiled merged PDF). File Types: the
   `.tex` and `tic402710280_AJ.pdf` as Manuscript file, `fig1.pdf`–`fig6.pdf` as figures, the rest as supporting
   LaTeX files. Compare the portal's own merged PDF with `tic402710280_AJ.pdf` (11 pages).
4. Abstract: paste `4_aj_form/abstract_plain.txt`.
5. Dual anonymous review: opt out.
6. Datasets: MAST yes (five DOIs) and IPAC yes (10.26133/NEA13, 10.26134/ExoFOP5), as listed in the details file. LLM use: yes, paste the disclosure paragraph from the acknowledgments.
7. Financial: 100% paid by you; no Publication Support Fund request.
8. Cover letter: paste `4_aj_form/COVER_LETTER.txt`. Submit.

## 3. arXiv v2 and Zenodo preprint version 3 (`2_arxiv_and_preprint/`)

The replacement already sent to arXiv carries the earlier files. If it is not yet announced, unsubmit it, replace the
files with `tic402710280_arxiv.tar.gz` from this bundle, and resubmit. Then publish `tic402710280.pdf` from the same
folder as version 3 of the Zenodo preprint record. Steps in `ARXIV.md`.

## 4. Indexing (any time)

- NASA ADS: create an account and link ORCID.
- ORCID: Works → Add → Search & link → DataCite → add doi:10.48550/arXiv.2610.26056.
- Google Scholar: create a profile; add the paper when it appears (usually 1–2 weeks).

## 5. While under review

- Revision tests prepared in parallel: the Sector 100/102 image-clock check and the Sector 102 systematics spread.
- At revision: add ExoFOP (doi:10.26134/ExoFOP5) as a reference entry, not only in the acknowledgments, and cite it
  where §1 uses it (AAS guide §2.14.6 asks for third-party DOIs in the bibliography).
- At revision: state in the prediction section that the Sector 114 transit will be observed at two-minute cadence
  under TESS DDT 106, approved by 2026 November 20 (`proposals/tess-ddt/`), and acknowledge the DDT program.
- Still to record here: the DOI of version 3 of the Zenodo preprint record (concept doi:10.5281/zenodo.23390316).
- Leave arXiv and Zenodo unchanged until acceptance; then update both to the accepted text, add the journal reference
  on arXiv, and submit the community TOI at ExoFOP.

## 6. Revision requested (minor): report of 2026 December 9

The reviewer recommends publication after minor changes. The file lapses six months after the report, on
2027 June 9. The response goes in the plain-text field of the resubmission form, each comment followed by its
reply, and changed text in the manuscript is set in bold. The report itself is confidential correspondence and is
not kept in this repository.

Reviewer (paraphrased):

1. Say which two transits the introduction means where it mentions "two transits".
2. In the photometry section, give the number of transits extracted for the analysis.
3. Describe the other events of the search: how many were already TOIs or known planets, and their typical
   periods, sizes and magnitudes.
4. Table 2: add calendar dates and uncertainties on the O−C values.
5. Use those uncertainties to discuss the significance of the timing variations.
6. Add a short note on the prospects for a Rossiter–McLaughlin measurement of the obliquity.

Data editor (paraphrased):

1. Cite the specific version of the data record (version 4, doi:10.5281/zenodo.23553448). For the pre-registration
   record: make README.md the default preview, change the resource type from "Other" to "Dataset", and give its DOI
   next to the citation in the manuscript.
2. Turn the MAST DOIs of the data-availability statement into reference entries.
3. Cite all three Astropy papers.

Status on 2026 December 14: a full draft of the revision is built (`release/journal/revision1/`, changes in bold) and
has been through one independent check of its new numbers and wording. The draft response to the reviewer quotes the
report and is kept outside this repository. Open before resubmission:

- Decide whether the data record gets a version 5 (revised code, `search_summary.json`, `toi_dispositions.csv`, the
  revised manuscript) and cite its DOI: set `DATA_VERSION` and `DATA_DOI` in `pipeline/paper_numbers.py`. With version 4
  the Data Availability section keeps "is not part of the record" for the search.
- Decide whether to make the data editor's two changes to the pre-registration record now or after the 2027 transits.
- Done: Gaia DR3 lists no `vbroad` for source 5828441289812582400 (IRSA and NOIRLab mirrors, December 14; the ESA
  archive was unavailable). Recorded in `results/candidates/gaia_vbroad_402710280.json` and stated in the Discussion.
- Add the line numbers of the final build to the response, then rebuild with
  `python pipeline/search_summary.py && python pipeline/paper_numbers.py && python pipeline/build_journal.py --revision 1`
  (bibtex must be rerun when `paper/refs.bib` changes).
- Not changed, noted by the check: the prediction uncertainty uses the rms of the four residuals (21.8 min); the
  unbiased scatter about a two-parameter fit is larger by sqrt(2) (30.8 min), which would raise sigma_pred at epoch 57
  from 34 to about 39 min.
