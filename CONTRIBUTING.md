# Contributing a solution

1. **Pick an id**: lowercase words joined by hyphens, e.g. `black-lens`. Create `solutions/<id>/`.

2. **Write `solution.py`.** Define `PARAMS` and `COORDS` (dicts of samplers, from
   `zoo.helpers.rr`, giving ranges *inside* the coordinate chart and the allowed parameter
   region) and `build(p)`, returning `(coords, g, A, ell)`:
   - `coords`: five SymPy symbols, in the order that fixes the orientation
   - `g`: 5×5 SymPy matrix in the conventions of `theories.yaml` (signature −,+,+,+,+)
   - `A`: the five components of the gauge potential
   - `ell`: the AdS radius for the gauged theory, `None` otherwise

   Start from a similar existing solution. If the paper uses different conventions, write the
   solution in its conventions and convert inside `build` (see `cclp-susy`); say so in the record.

3. **Write `record.yaml`** following `schema/record.schema.json`. Fields are display-mode
   LaTeX, one equation per list item. Add new references to `references.yaml`, taking the data
   from INSPIRE-HEP, then run `python scripts/fetch_inspire.py` to add its INSPIRE number and BibTeX. Add `relations` for what this solution reduces to, each with a `kind`
   (`special-case`, `limit`, `near-horizon`, …) and an optional short `condition` such as
   `j = 0`. Only record outgoing relations: if your new solution is a limit of an existing one,
   add the relation to the existing record instead. The map lays itself out; set `short_name`
   if the full name is too long for a map label.

4. **Run the checks**
   ```bash
   python scripts/validate.py
   python scripts/verify.py <id>
   python scripts/build.py && open _site/index.html
   ```
   If the verifier reports the other orientation, either your coordinate order differs from
   the one you declared, or the sign of the Chern–Simons term is flipped relative to
   `theories.yaml`. Fix the record or the solution, not the tolerance.

5. **Classification.** Set `classification.case` to the class in
   `classifications/<theory>.yaml` that the solution belongs to, and `form: written` if its
   fields are written in that class's general form. To add or extend a classification, add a
   check under `classifications/checks/` that builds the general construction from random data,
   and reference it from the yaml with its orientation.

6. **Open a pull request.** CI reruns everything. Every addition is reviewed by a maintainer,
   who checks the record against the original paper: passing the equations of motion does not
   prove that the entry matches its reference.
