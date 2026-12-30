# Almost static black holes in semiclassical gravity lose mass by light at least at Hawking's rate if little falls in

**Arhan Canli** (Quantavane). Preprint, version 1.0.1, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In semiclassical gravity the metric is classical, and quantum fields act on it through the mean value of their stress tensor. An earlier preprint, [quantavane-black-holes-lose-mass](https://github.com/arhancanli/quantavane-black-holes-lose-mass), shows for the simplest quantum field, a massless scalar field, that a black hole that is almost at rest must lose mass at least at about Hawking's rate, whatever state the field is in, if little falls in. Does this also hold for light?

## Result
**Hypotheses.** Spherical symmetry; the matter is the free electromagnetic field, in any state of Hadamard type for the field strength, alone or together with free massless scalar fields in any joint state; the semiclassical Einstein equation, curvature-squared terms allowed; for a time L, from a little inside the horizon out to r = 2ρM, the metric is ε-close (finitely many derivatives, in units of M) to the Schwarzschild metric of mass M; ε and (1 + ln M)ε² are small. Here ρ is large, depending on the number d > 0 below.

**Theorem on the mass.** After a delay of order M(1 + ln(1 + εM²)), and until such a time before the end, the mass inside the sphere r = ρM falls in every time span Δ that is at least as long as the delay by at least

    (1 − d) · (λ/M²) · Δ  −  (8/d) · (energy that falls in through r = ρM).

For light alone λ = 3.364·10⁻⁵ in Planck units, which is Hawking's rate for photons (D. N. Page, 1976). Each scalar field adds 7.44·10⁻⁵. The masses at the beginning and at the end are averages over a time of order M.

**Theorem on solutions.** For each length L, fixed in units of M, and for all sufficiently large M there are exact solutions with a Hadamard state, with light alone and also with light and scalar fields, that satisfy all hypotheses. If L is larger than a constant, the window is longer than the delay. The mass falls at the rate λ/M² up to a relative error of order (ln M)/M². So for light alone the number λ in the theorem on the mass cannot be replaced by a larger one.

**Unruh's state for light.** For the second theorem the paper constructs Unruh's state for the field strength on the Schwarzschild metric, with positivity and the Hadamard property across the horizon. It starts from the theorem of K. Sanders on thermal states of scalar fields (arXiv:1310.5537).

## What is not shown
- The state is fitted to the metric, and the length of the window is fixed in units of M. Nothing is proved about longer windows, about the state that a collapse produces, about a state that is given in advance, or about uniqueness.
- Light is free here: no charged particles, no pair creation, no scattering of light by light. Spin one half, gravitons, interacting fields and rotating holes are not treated.
- The theorem is about the mean value of the mass inside r = ρM. Waves scattered back from outside count as falling in. There is no upper bound for the loss, and nothing is said about the end of a hole.
- The constants are not computed. For light alone they are not uniform in one combination of the coefficients of the curvature-squared terms.

## How it works
Maxwell's equations see the light cones only. After division of the metric by r² each of the two polarisations of light is a scalar field without its spherical waves, on every spherical metric, also if it changes in time. The energy that crosses a sphere is a sum of squares. The spherical part of light is the charge, which is constant. So the steps of the earlier preprint go through. Two points are different. If there are several fields, the Einstein equation bounds only the sum of their stress tensors; therefore the energy inequalities are added first. And waves of light have a stress tensor without trace, so they cannot correct the trace of the equation; therefore the trace is solved as an equation for the metric before the state is fitted.

## Relation to earlier work
The proofs use the lemmas of the earlier preprint by number and prove what changes. That preprint is not peer reviewed either. The energy inequality goes back to C. J. Fewster and C. J. Smith (arXiv:gr-qc/0702056); for light see C. J. Fewster and M. J. Pfenning (arXiv:gr-qc/0303106). The stress tensor of light in the Hadamard form is due to M. R. Brown and A. C. Ottewill (1986); we use the explicit form of A. Belokogne and A. Folacci (arXiv:1512.06326). B. P. Jensen, J. G. McLaughlin and A. C. Ottewill calculated the tensor of light in Unruh's state numerically (1991). For the scalar field C. Dappiaggi, V. Moretti and N. Pinamonti constructed Unruh's state (arXiv:0907.1034), and D. Häfner and C. Klein did this for the Teukolsky scalars on Kerr spacetimes (arXiv:2602.09796). For the state after a collapse S. Massar derived Hawking's law with back-reaction by an argument of self-consistency (arXiv:gr-qc/9411039). S. Abdolrahimi, D. N. Page and C. Tzounis (arXiv:1607.05280) constructed an approximate metric of an evaporating hole to first order, also for light, from an approximate stress tensor in Unruh's state, without a proved error bound. (This reference was missing before version 1.0.1.) The search for earlier work was limited; Section 8 of the paper says what was looked at. We make no claim of priority.

## Program
The proofs are by hand and do not use a computer. `programs/checks.py` (Python 3.12, numpy, scipy, sympy; less than one minute) computes the numbers of Section 7 in floating-point arithmetic without error bounds: Hawking's rate for photons with two methods, the monotone quantity used at the horizon, the infalling part in Unruh's state, and symbolically the reduction of Maxwell's equations on time dependent spherical metrics. Controls with a wrong temperature, a wrong potential and a wrong wave equation must fail.

    cd programs
    pip install numpy==2.5.4 scipy==1.18.1 sympy==1.14.0
    ./run_and_check.sh python3 checks.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
