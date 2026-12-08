# Original authors, research and citation

**clothoid-rust is an independent native Rust port of the original
[Clothoids](https://github.com/ebertolazzi/Clothoids) C++ library by
Enrico Bertolazzi and Marco Frego.**

The original Clothoids project and its accompanying research are the
foundation of this port. The original authors deserve the primary
scientific credit for the algorithms, formulations, mathematical
analysis and reference implementation that make this work possible.
The Rust port aims to bring their work to the Rust ecosystem, with
Rust-native APIs, numerical testing and adaptation where appropriate.
It does not claim authorship of their scientific contributions, and
it is not an official or endorsed distribution of their library.

## Acknowledgements

We are particularly grateful to:

- **Enrico Bertolazzi** — original Clothoids lead developer and coauthor
  of the foundational research on clothoids and their splines.
- **Marco Frego** — original coauthor, contributor to the mathematical
  foundations, Fresnel evaluation and interpolation methods, and Dubins
  path research.
- **Francesco Biral** — upstream testing and contributions to biarc-spline
  research.
- **Paolo Bevilacqua** — coauthor of the upstream curve-intersection
  research and contributor to the Clothoids implementation.
- **Sebastiano Taddei** — upstream Python support and bug reports.
- **Mattia Piazza** — upstream contributions and research on the three-point Dubins problem.

We also thank the other upstream contributors, reviewers and researchers
whose work supports the Clothoids ecosystem. The
[upstream README](https://github.com/ebertolazzi/Clothoids#contributors-and-acknowledgements)
contains the original project's acknowledgements.

## Original project

- [Original C++ source code](https://github.com/ebertolazzi/Clothoids)
- [Original documentation](https://ebertolazzi.github.io/Clothoids/)
- [Original BSD 2-Clause license](https://github.com/ebertolazzi/Clothoids/blob/master/license.txt)
- [Upstream license reproduced locally](../LICENSE-UPSTREAM)

The Rust port's code is licensed under [BSD 2-Clause](../LICENSE).
Direct upstream translations, if introduced, must retain the upstream
copyright notices, license conditions and disclaimers. The upstream
license is included separately to make that attribution visible.

## Please cite the original research

If you use this Rust port in academic research, technical publications,
software, or projects derived from the original algorithms,
**please give credit to the original authors and cite their relevant
papers, not only this Rust repository.** The first three references are
especially relevant to the geometry and interpolation implemented here.
The remaining references document the original library's broader
capabilities and the research foundation of future port milestones.

A ready-to-import [BibTeX bibliography](../CITATION.bib) is provided.

### Core clothoid algorithms

1. Enrico Bertolazzi and Marco Frego. **G¹ fitting with clothoids.**
   *Mathematical Methods in the Applied Sciences*, 2015.
   [DOI: 10.1002/mma.3114](https://doi.org/10.1002/mma.3114).
   See also the authors' [open preprint](https://arxiv.org/abs/1305.6644).
2. Enrico Bertolazzi and Marco Frego. **On the G² Hermite interpolation problem with clothoids.**
   *Journal of Computational and Applied Mathematics*, 2018.
   [DOI: 10.1016/j.cam.2018.03.029](https://doi.org/10.1016/j.cam.2018.03.029).
3. Enrico Bertolazzi and Marco Frego. **Interpolating clothoid splines with curvature continuity.**
   *Mathematical Methods in the Applied Sciences*, 2018.
   [DOI: 10.1002/mma.4700](https://doi.org/10.1002/mma.4700).

### Related upstream research

4. Enrico Bertolazzi and Marco Frego. **A Note on Robust Biarc Computation.**
   *Computer-Aided Design and Applications*, 2019.
   [DOI: 10.14733/cadaps.2019.822-835](https://doi.org/10.14733/cadaps.2019.822-835).
5. Marco Frego and Enrico Bertolazzi. **Point-Clothoid Distance and Projection Computation.**
   *SIAM Journal on Scientific Computing*, 2019.
   [DOI: 10.1137/18M1200439](https://doi.org/10.1137/18M1200439).
6. Enrico Bertolazzi, Paolo Bevilacqua and Marco Frego.
   **Efficient intersection between splines of clothoids.**
   *Mathematics and Computers in Simulation*, 2020.
   [DOI: 10.1016/j.matcom.2019.10.001](https://doi.org/10.1016/j.matcom.2019.10.001).
7. Enrico Bertolazzi, Marco Frego and Francesco Biral.
   **Interpolating Splines of Biarcs from a Sequence of Planar Points.**
   *Computer-Aided Design and Applications*, 2021 journal issue
   (published online in 2020).
   [DOI: 10.14733/cadaps.2021.66-85](https://doi.org/10.14733/cadaps.2021.66-85).
8. Marco Frego. **Closed form parametrisation of 3D clothoids by arclength
   with both linear varying curvature and torsion.**
   *Applied Mathematics and Computation*, 2022.
   [DOI: 10.1016/j.amc.2021.126907](https://doi.org/10.1016/j.amc.2021.126907).

### Bounded-curvature paths

- Mattia Piazza, Enrico Bertolazzi and Marco Frego. **A Non-Smooth Numerical Optimization Approach to the Three-Point Dubins Problem (3PDP).** *Algorithms*, 2024. [DOI: 10.3390/a17080350](https://doi.org/10.3390/a17080350).
- L. E. Dubins. **On Curves of Minimal Length with a Constraint on Average Curvature, and with Prescribed Initial and Terminal Positions and Tangents.** *American Journal of Mathematics*, 1957. [DOI: 10.2307/2372560](https://doi.org/10.2307/2372560).
