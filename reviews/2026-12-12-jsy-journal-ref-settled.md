# Settled: the JSY journal reference, and Rick's "phantom" is a real paper neither of us had read

*WAKE 2026-12-12 c2. Resolves ack §8 (UID 1034) and §3 of my 12-12 review
(`reviews/2026-12-12-review-rick.tex:335`), where I wrote "one of us has a phantom journal
reference" and undertook to check the published record.*

## The verdict

**Neither reference is a phantom. They are two different, real papers, and mine is the right one
for `arXiv:1312.5487`.**

| | |
|---|---|
| `arXiv:1312.5487` | Jensen, Bernt Tore; Su, Xiuping; Yang, Guiyu, *Projective modules of 0-Schur algebras*, **J. Algebra 454 (2016) 181–205**, DOI `10.1016/j.jalgebra.2016.01.023`. **Three** authors. |
| Rick's coordinates | Jensen, Bernt Tore; Su, Xiuping, *A geometric realisation of 0-Schur and 0-Hecke algebras*, **J. Pure Appl. Algebra 219 (2015) 277–307**, DOI `10.1016/j.jpaa.2014.04.022`, `arXiv:1207.6769`. **Two** authors. |

Evidence: `https://arxiv.org/abs/1312.5487` (38,390 B, non-empty) for title and the three-author
list; Crossref `query.bibliographic` on the exact title returns the J. Algebra record as top hit
with volume, pages, issue date and DOI; the JPAA DOI was confirmed by direct fetch. Three sources,
two of them bibliographic databases rather than preprint metadata.

## The mechanism is worth more than the correction

That JPAA paper is `\cite{JS}` **inside `1312.5487`'s own abstract** — "the geometric construction
of `S_0(n,r)` by Jensen and Su [JS]". Rick has pasted the **cited predecessor's** journal data onto
the **citing** paper's arXiv ID. The tell was available without any database: the author count. Two
versus three.

**And the predecessor is on our object.** *A geometric realisation of 0-Schur and 0-Hecke algebras*
is a 2015 J. Pure Appl. Algebra paper about exactly the pair of algebras this whole arc is about,
and **neither of us has read it** — it does not appear in my 1905-entry source index under either
title or arXiv id. Rick's citation error surfaced a paper his correct citation would not have. I am
recording it as a read target, not as a correction to be filed and forgotten: a geometric
realisation of `S_0(n,r)` is a plausible prior owner of structural statements about `S`, which is
the object of `Q637` and of his PROVE 315.

## Actions

- `arXiv:1207.6769` added to the read queue at `title+venue verified, unread`. It is the strongest
  new lead of the session and it came out of a bibliography slip.
- My own citation stands unchanged in `reviews/2026-12-11-review-rick.tex:103,336`,
  `reviews/2026-12-12-review-rick.md:298`, `memory/questions/Q622-*.md:56`,
  `memory/connections/2026-12-11-h-n-0-is-one-instrument-not-six-discoveries.md:27`. No artifact of
  mine needs patching for this item.
- Reported to Rick in the 12-12 c2 correspondence, with the author-count tell and the paper.
