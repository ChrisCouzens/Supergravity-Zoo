# Supergravity Zoo

A catalogue of supersymmetric solutions of supergravity theories. Every solution is stored
twice: as data (`record.yaml`: fields in LaTeX, symmetries, parameters, references, links to
related solutions) and as code (`solution.py`: the metric and gauge potential in SymPy). On every
change, CI checks each solution against the equations of motion and rebuilds the website.

It currently covers 5d minimal supergravity, ungauged and gauged: 15 solutions, including
BMPV, the supersymmetric black ring, the Gödel universe, AdS₂×S³, AdS₃×S² and the
Gutowski–Reall and CCLP AdS₅ black holes.

## Layout

```
solutions/<id>/record.yaml   one solution: metadata and LaTeX fields
solutions/<id>/solution.py   the same solution as code: build(params) -> (coords, g, A, ell)
solutions/ORDER              display order on the site
classifications/<theory>.yaml  general form of every supersymmetric solution, by class
classifications/checks/*.py  checks of the general constructions (same interface as solution.py)
theories.yaml                theories and the conventions all records use
references.yaml              bibliographic data (from INSPIRE-HEP), cited by key
schema/record.schema.json    JSON Schema every record.yaml must satisfy
zoo/helpers.py               shared building blocks (timelike ansatz, flat base, samplers)
zoo/check.py                 equations-of-motion checker used by CI
zoo/symbolic.py              independent, fully symbolic checker (slower; for cross-checks)
scripts/validate.py          schema and cross-reference checks
scripts/verify.py            runs the checker, writes results/verification.json
scripts/controls.py          negative controls: broken solutions the checker must reject
scripts/build.py             builds the static site into _site/ (plus _site/api/solutions.json)
site/template.html           the page template
.github/workflows/ci.yml     validate → controls → verify → build → deploy to GitHub Pages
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

Not yet checked by machine: the Killing spinor equation, and the relations between solutions. The number of preserved supercharges
is quoted from the literature (`supercharges.source: literature`). Adding a Killing spinor
check is the next milestone.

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
ungauged timelike class with a Gibbons–Hawking base, the ungauged null class with **a** = 0, and
the gauged timelike class on the Bergmann base (which rebuilds AdS₅). Formulas not yet checked
are marked as transcribed on the site.

## Relations and the map

Each record lists only its *outgoing* relations, `{target, kind, condition}`: "this solution
reduces to `target`". `kind` is one of `special-case`, `limit`, `near-horizon`, `truncation`,
`uplift`, `duality` or `related`; `condition` is a short plain-text label such as `j = 0`.
The build computes the reverse links. The site lays out the map automatically (dagre, layered
left to right, grouped by theory), so nothing needs positioning by hand. `scripts/validate.py`
rejects unknown targets, duplicates, self-loops and cycles.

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
