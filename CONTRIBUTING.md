# Contributing a solution

1. **Pick an id**: lowercase words joined by hyphens, e.g. `black-lens`. Create `solutions/<id>/`.

2. **Write `solution.py`.** Define `PARAMS` and `COORDS` (dicts of samplers, from
   `zoo.helpers.rr`, giving ranges *inside* the coordinate chart and the allowed parameter
   region) and `build(p)`, returning `(coords, g, A, ell)`:
   - `coords`: five SymPy symbols, in the order that fixes the orientation
   - `g`: 5×5 SymPy matrix in the conventions of `theories.yaml` (signature +,−,−,−,−)
   - `A`: the five components of the gauge potential
   - `ell`: the AdS radius for the gauged theory, `None` otherwise

   Start from a similar existing solution. If the paper uses different conventions, write the
   solution in its conventions and convert inside `build` (see `cclp-susy`); say so in the record.

3. **Write `record.yaml`** following `schema/record.schema.json`. Fields are display-mode
   LaTeX, one equation per list item. Add new references to `references.yaml`, taking the data
   from INSPIRE-HEP. Add `relations` for limits (`direction: to` means *this* solution reduces
   to the target). Add a `graph` position if it should appear in the graph on the front page.

4. **Run the checks**
   ```bash
   python scripts/validate.py
   python scripts/verify.py <id>
   python scripts/build.py && open _site/index.html
   ```
   If the verifier reports the other orientation, either your coordinate order differs from
   the one you declared, or the sign of the Chern–Simons term is flipped relative to
   `theories.yaml`. Fix the record or the solution, not the tolerance.

5. **Open a pull request.** CI reruns everything. Every addition is reviewed by a maintainer,
   who checks the record against the original paper: passing the equations of motion does not
   prove that the entry matches its reference.
