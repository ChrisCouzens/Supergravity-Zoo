# Supergravity Zoo

A catalogue of supersymmetric solutions of supergravity theories. Every solution is stored
twice: as data (`record.yaml`: fields in LaTeX, symmetries, parameters, references, links to
related solutions) and as code (`solution.py`: the metric and gauge potential in SymPy). CI checks changed physics against the equations of motion, reuses matching successful results, and rebuilds the website.

It currently covers 5d minimal supergravity, ungauged and gauged: 33 solutions, including
BMPV (also in Taub-NUT), single and concentric black rings (also in Taub-NUT), the black lens,
a smooth bubbling solution, every known maximally supersymmetric solution (Minkowski,
AdS₂×S³, AdS₃×S², near-horizon BMPV, the Gödel universe and the plane wave), the
Gutowski–Reall and CCLP AdS₅ black holes, AdS₃×H² and the Siklos–Kaigorodov waves. Both
classifications (timelike and null classes, ungauged and gauged) are given in full. Every
entry is checked against the field equations and has its supersymmetry counted by machine.

## Layout

```
solutions/<id>/record.yaml   one solution: metadata and LaTeX fields
solutions/<id>/solution.py   the same solution as code: build(params) -> (coords, g, A, ell)
solutions/ORDER              display order on the site
classifications/<theory>.yaml  general form of every supersymmetric solution, by class
classifications/checks/*.py  checks of the general constructions (same interface as solution.py)
ads/<theory>.yaml            supersymmetric AdS solutions by AdS dimension (shown on their own tab)
theories.yaml                theories and the conventions all records use
references.yaml              bibliographic data (from INSPIRE-HEP), cited by key
references.bib               the INSPIRE BibTeX record of each reference (scripts/fetch_inspire.py adds new ones)
CITATION.cff, .zenodo.json   how to cite the Zoo; add the Zenodo DOI to CITATION.cff to show it on the site
examples/                    worked example: a notebook that checks one solution from its JSON file
schema/record.schema.json    JSON Schema every record.yaml must satisfy
zoo/helpers.py               shared building blocks (timelike ansatz, flat base, samplers)
zoo/check.py                 equations-of-motion checker used by CI
zoo/killing.py               Killing spinor counter (supercharges preserved)
zoo/quotients.py             supercharges surviving a quotient by a U(1) isometry
zoo/gh.py                    axisymmetric multi-centre Gibbons–Hawking solutions and their regularity
zoo/gh3d.py                  multi-centre Gibbons–Hawking solutions with centres anywhere in R³
zoo/symbolic.py              independent, fully symbolic checker (slower; for cross-checks)
zoo/iib.py                   type IIB equations-of-motion checker for solutions written as JSON
scripts/check_iib.py         runs it: python scripts/check_iib.py file.json (format: iib/README.md)
iib/examples, iib/controls   IIB test solutions and negative controls (run in CI)
scripts/validate.py          schema and cross-reference checks
scripts/verify.py            runs the checker, writes results/verification.json
scripts/controls.py          negative controls: broken solutions the checkers must reject
scripts/calibrate_killing.py reproduces how the supercovariant connection's coefficients were fixed
scripts/export.py            the downloadable JSON of each solution (_site/data/), called by build.py
scripts/build.py             builds the static site into _site/ (plus _site/api/*.json)
site/style.css, common.js    the stylesheet and script shared by every page
site/guide.html              the guide: how to read an entry, glossary, worked example
site/home.html               the home page template (overview grid, how solutions are checked)
site/template.html           the page template for 5d minimal (_site/5d-minimal.html)
site/ads.html                the page template for the AdS-by-dimension tabs
.github/workflows/ci.yml     plan → affected physics checks → validate/build → deploy to GitHub Pages
```

## Running locally

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python scripts/validate.py
python scripts/verify.py            # or: python scripts/verify.py bmpv black-ring
python scripts/controls.py
python scripts/build.py             # then open _site/index.html
```

A full verification run takes about a minute.

## Conventions

Signature (−,+,+,+,+): the conventions of Gauntlett, Gutowski, Hull, Pakis and Reall
(hep-th/0209114) with the signature reversed (g → −g, A unchanged). The checked equations are

    R_ab − 2 (F_ac F_b^c − (1/6) g_ab F²) + (4/ℓ²) g_ab = 0,     d⋆F + (2/√3) F∧F = 0

with ℓ → ∞ in the ungauged theory. Full definitions, including the curvature and Hodge-star
sign conventions, are in `theories.yaml`. Because of the Chern–Simons term, a solution depends
on orientation: each record declares the sign of ε₀₁₂₃₄ in its own coordinate order, and the
verifier checks that this sign is the one that works.

## What "verified" means

`scripts/verify.py` takes exact derivatives of the metric and gauge potential up to second
order, then assembles the Ricci tensor, F, ⋆F and F∧F in 50-digit arithmetic. It does this
at random points in the coordinate chart, for random parameter values (2 parameter draws × 3
points by default). A solution passes if every component of both equations is below 10⁻³⁰;
genuine solutions sit at about 10⁻⁴⁷ (round-off), while the negative controls fail at
10⁻⁴ or above.

Supersymmetry is counted too: Killing spinors are parallel sections of the supercovariant
connection, so `zoo/killing.py` computes the dimension of the joint kernel of its curvature and
the curvature's covariant derivative at random points, from the metric and gauge field alone.
`verify.py` fails if the count differs from the record. The connection's coefficients were fixed
by requiring flat connections for the known maximally supersymmetric solutions (and exactly two
supercharges for Gutowski–Reall); see `scripts/calibrate_killing.py`. Controls: a non-extremal
black hole and an off-BPS CCLP black hole give 0.

Not machine-checked: the relations between solutions (taken from the literature), and global
regularity beyond the stated conditions (for multi-centre solutions, the bubble equations are
imposed exactly, but positivity and the absence of closed timelike curves were checked only on a grid).

## Classifications

`classifications/<theory>.yaml` describes, for each theory, the general supersymmetric
solution in each class (timelike or null Killing vector): its general form, the conditions,
notes, any subclasses (such as the Gibbons–Hawking construction), the maximally supersymmetric
solutions, and a status line saying what has been checked. Each record says which class it
belongs to (`classification: {case, form, base}`), with `form: written` when its fields are in
the class's form and `equivalent` otherwise.

Where possible, the general constructions are verified too: `classifications/checks/` holds
builds with random data (for example, random harmonic functions for the Gibbons–Hawking
construction), which `scripts/verify.py` runs alongside the solutions. Currently checked: the
ungauged timelike class with a Gibbons–Hawking base; the ungauged null class in general form
(including **a** ≠ 0, where the field equations are shown to reduce exactly to the equation for
𝓕); the gauged timelike class on the Bergmann base and on Gutowski–Reall written in this form
(checking f, G⁺, F and λ¹); and the gauged null class on the Siklos–Kaigorodov waves. Anything
not yet checked is marked as transcribed on the site.

## Supersymmetric AdS solutions of M-theory, IIB and IIA

Three further tabs (`m-theory-ads.html`, `iib-ads.html`, `iia-ads.html`, one per `ads/<theory>.yaml`; the
page tabs are generated by `scripts/build.py`) organise supersymmetric AdS$_n$ solutions by $n$. The M-theory tab covers supersymmetric AdS$_n$ solutions of eleven-dimensional
supergravity by $n$, from `ads/m-theory.yaml`: how many supercharges each dimension allows
(Gutowski–Papadopoulos), which are realised, the non-existence results (no AdS$_6$, nothing above 16
supercharges except locally AdS$_4\times S^7$ and AdS$_7\times S^4$), and, where a classification
exists, its general local form and conditions, with equation numbers from the papers cited. Known
solutions are listed under each case, each with a JSON file checked against the field equations.
The IIB and IIA tabs follow the same pattern (counting of Beck–Gutowski–Papadopoulos, the results above 16
supercharges, and each dimension's classifications); their storage conventions are not fixed yet, so every
equation there is quoted in the conventions of the paper cited. `scripts/validate.py` checks that every reference cited in `ads/*.yaml` is in `references.yaml`.

## Type IIB checker

`scripts/check_iib.py` checks type IIB solutions written as JSON: coordinates, parameters, the metric as a
line element, the dilaton and axion, and $H$, $F_3$, $F_5$ written as differential forms (`dX` for basis
one-forms, `*` for the wedge product, `d(...)` for the exterior derivative). It checks the Einstein, dilaton,
axion, $F_3$ and $H$ equations, all Bianchi identities and the self-duality of $F_5$, at random points, in
both orientations, in the conventions of Polchinski's textbook in Einstein frame. It runs in CI on thirteen
test solutions (AdS$_5\times S^5$, D3, D5, NS5 and D7 branes, AdS$_3\times S^3\times T^4$, Klebanov–Tseytlin, Klebanov–Strassler
and SL(2,ℝ) transforms, which between them exercise every term) and eight broken controls. See `iib/README.md`.

Functions known only through an ODE or an integral can be given as first-order ODE systems (`odes` in the
JSON); the checker solves them to full working precision by Bulirsch–Stoer extrapolation and, for exact
derivatives, eliminates derivatives of the unknowns through the ODE. Klebanov–Strassler, whose warp factor
has no closed form, is checked this way. For metrics too large to differentiate symbolically, the
curvature can be taken by high-precision finite differences instead (`"derivatives": "numeric"`, chosen
automatically for large metrics); CI runs every example both ways.

## Relations and the map

Each record lists only its *outgoing* relations, `{target, kind, condition}`: "this solution
reduces to `target`". `kind` is one of `special-case`, `limit`, `near-horizon`, `truncation`,
`uplift`, `duality` or `related`; `condition` is a short plain-text label such as `j = 0`.
The build computes the reverse links. The site lays out the map automatically (dagre, layered
left to right, grouped by theory), so nothing needs positioning by hand. `scripts/validate.py`
rejects unknown targets, duplicates, self-loops and cycles.

## What the site publishes

The site shows results, not the working record. `scripts/build.py` (the `public_*` functions) leaves out
check-file paths, residuals, run dates and the `status`, `checked` and `susy_counted` notes, which stay in the
YAML files. A solution with a check file is shown as "Verified". To tell readers something, use the public fields:
`notes`; `source` on a case (where its equations come from); `form_checked: true` on a case whose general form has
been checked; and `correction` on a solution (how the form given differs from the paper as printed).

On every page, colour is the fraction of supersymmetry preserved and fill (solid, hatched, empty) is how far a
classification goes; both are defined at the top of `site/style.css`.

## Deployment

On a push to `main`, the workflow builds the site and deploys it to GitHub Pages. To enable
it, go to **Settings → Pages** in the repository and set **Source** to **GitHub Actions**.
The site is then served at `https://<user>.github.io/Supergravity-Zoo/`.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). In short: add a folder under `solutions/`, write
`record.yaml` and `solution.py`, run the three scripts, and open a pull request.

## Citing and licence

Please cite the original papers for any solution you use (listed in each record), and the
Supergravity Zoo itself. A Zenodo DOI will be added for tagged releases. Code: MIT
(`LICENSE`). Data: CC BY 4.0 (`DATA_LICENSE.md`).

## AdS verification evidence

AdS page badges and downloaded solution JSON use the same evidence reader,
`scripts/ads_verification.py`. A field-equation badge requires a successful result
for **every case** in the entry's check file, in an allowed orientation. Negative
controls do not count as verified solutions. The result must include the SHA-256
of the current JSON input and checker module, residuals below its recorded
tolerance, and positive sampling counts. Historical prose flags and results
without this provenance do not award badges. Changing an input or checker
invalidates its old badge until the check is rerun.

The three `scripts/check_{m11,iia,iib}.py` commands write this provenance with
`--out`. For example:

```bash
python scripts/check_m11.py m11/ads/ads2-s3-cy3.json --out results/m11-ads.json
python scripts/build.py
```

The build reads result JSON files in `results/` by default. Use repeated
`--ads-results path.json` options to select reports explicitly. Where reports
conflict, the latest recorded result for an input and named case takes precedence;
a newer failure cannot be replaced by an older success. CI combines matching cached shards with newly checked shards before building the site.

The eleven-dimensional curvature-kernel calculation is a **local upper bound** on
Killing spinors, not a proof of global supersymmetry. Current records from
`python scripts/count_m11_susy.py <solution-id>` are shown as such. Published
supersymmetry counts remain distinct. A general-form check can be attached with
`form_check: path/to/check.json`; a historical `form_checked: true` flag alone
cannot award a badge.

## Literature catalogue

`literature/catalogue.json` is the committed, offline snapshot of the numbered
papers in the local `Tex_Refs` collection. `scripts/sync_literature.py` imports
metadata and BibTeX from INSPIRE, deduplicates papers by arXiv number, and retains
the theory labels from their folders:

```bash
python scripts/sync_literature.py
python scripts/build.py
```

The sync command fetches missing metadata; `--refresh` refetches all records.
`--offline` uses the existing snapshot, cached INSPIRE data and repository
references. New papers without metadata make the sync fail without overwriting
the snapshot. `--import-cache DIRECTORY` can import previously downloaded
INSPIRE API JSON and BibTeX. Commit the refreshed snapshot when adding papers.

The build publishes `literature.html`, `api/literature.json` and
`data/literature.bib`. It needs neither the local TeX files nor network access.
The TeX sources themselves are not copied into the site. Search covers titles,
authors, arXiv numbers, abstracts and collection notes, with theory, dimension,
coverage and sorting controls. AdS dimensions are mentions in titles, abstracts
or collection notes, so they can include asymptotic factors.

Coverage is regenerated from the current catalogue: **linked solution entries**
means explicit solution references, **cited** means a broader catalogue citation,
and **not yet linked** means neither has been recorded. Inclusion is not a
verification claim. The catalogue links back to the original papers and offers
INSPIRE BibTeX copying and downloads.

Run the focused regression checks with `python -m unittest discover -s tests`.

## Global geometry and classification assumptions

`ads/metadata/m-theory.yaml` annotates all 55 listed M-theory solutions across
AdS7, AdS5, AdS4, AdS3 and AdS2, plus the excluded AdS6 and higher-dimensional
sectors. The overlay is validated against `schema/ads-metadata.schema.json`
and merged during validation and site building, leaving executable physics
inputs and their verification fingerprints unchanged.

Each solution records completion, compactness, topology, regularity, explicit
source content, flux quantisation, boundary/identification conditions and
parameter restrictions. These are literature properties of the named family
under the stated conditions. `record_scope: local_representative` means the
displayed fields and numerical samples are local; family-level smoothness
does not certify a sample's global completion. `not_recorded` means unknown
in the record, and source status `none` refers to the near-horizon geometry,
not the absence of branes in a parent construction. `not_imposed` means the
local representative has not imposed integer or shifted flux periods.

Dimension and case classifications state their kind, assumptions, global
scope and limitations. Non-existence results retain their compactness,
smoothness and boundary hypotheses. Each claim group cites reference keys
and locations in the original papers; bibliography records use INSPIRE data.
The mixed AdS3 and AdS2 examples collections have no shared supersymmetry count.
The electric GK equations apply to the electric static subclass, rather than
the magnetic and rotating examples collected alongside it. AdS4's theorem for
more than 16 supercharges retains both its smooth compact hypothesis and its
alternative isometry-algebra hypothesis.

Excluded sectors use `kind: non_existence`, explicit theorem assumptions and
empty solution mappings; they cannot gain placeholder solution records. Empty
case lists are supported for an excluded sector with no cases. The higher-
dimensional exclusion identifies the catalogue's integrated Einstein-equation
argument and cites the field equation, rather than attributing it to a paper's
supersymmetry-counting theorem. Scoped exclusion labels are used in the overview.
`source_content.status: branch_dependent` distinguishes the smooth spindle and
smeared-M2 disc completions of the same local family. Smooth free lens-space
quotients, fixed-point orbifolds and singular interval completions have separate
regularity records.

The site renders these annotations separately from numerical evidence and
includes them in `api/m-theory-ads.json` and the solution JSON downloads under
`global_properties` and `classification_scope`. All cases and solutions in
an annotated dimension must be covered; unknown references, unmatched IDs
or invalid status values fail validation. Extend the same overlay format to
other dimensions or theories as their assumptions are reviewed.

## Fast website updates and selective physics checks

The workflow has separate planning, physics, website-build and deployment jobs.
Every push still runs record validation, the focused regression suite and the
classification-condition sanity checks. It then builds and deploys the site
using current verification evidence.

`scripts/ci_physics.py` fingerprints each physics shard. Its fingerprint covers
its selected executable inputs, checker drivers, local Python import dependencies,
`requirements.txt`, shared conventions, and the declared Python/runner image.
The eleven-dimensional checker's dynamic dependency on the IIB engine is included
explicitly. Stable filename buckets prevent a new solution from reshuffling the
other shards. No Git diff or commit message is needed to decide whether a result
is reusable.

| Changed files | Heavy work |
| --- | --- |
| Website templates, literature snapshot, references or documentation | None when matching evidence is cached |
| One AdS JSON input | Its theory's affected shard; relevant calibration/numeric checks if they use that input |
| A theory-specific checker | Shards depending on that checker |
| Shared numerical engine, conventions or declared dependencies | All affected consumers |
| Five-dimensional solution code, records or classification checks | Five-dimensional verification and negative controls |

Only successful results are cached. Each cached shard has a receipt containing
its complete input fingerprint and hashes of its reports. Missing, changed,
corrupt or incomplete evidence causes that shard to run again. A failed worker blocks the build and deployment, and the rerun batch’s old success receipts are invalidated in the saved snapshot so a later website-only push cannot hide that failure (including after a rerun of an older workflow attempt). The site build validates every receipt again;
it does not fall back to the tracked historical reports. Only main-branch runs
save shared caches, and physics evidence is saved before rendering the website
so a rendering failure does not discard successful calculations.

The first run, or an evicted cache, needs to populate the missing results once.
Subsequent routine updates use the fast path. A weekly Monday 04:00 UTC run forces
the full physics suite; **Run workflow → full_verification** does the same on
demand. A normal manual run can reuse matching evidence. Cached results remain
numerical evidence for their recorded inputs, not mathematical proofs.

For local inspection, without running any physics:

```bash
python scripts/ci_physics.py describe
python scripts/ci_physics.py plan
```

The planner writes `work/physics-plan.json` and reports which checks are missing
from `work/physics-cache`. CI's validated JSON reports are also available in the
run's `verification` artifact.
