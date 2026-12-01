# cptp

% The README's badges, above its docs:start marker.

[![Docs](https://img.shields.io/badge/docs-spoorendonk.dk%2Fcptp-0f766e.svg)](https://spoorendonk.dk/cptp/)
[![arXiv](https://img.shields.io/badge/arXiv-2607.04497-b31b1b.svg)](https://arxiv.org/abs/2607.04497)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20844234.svg)](https://doi.org/10.5281/zenodo.20844234)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/spoorendonk/cptp/blob/main/LICENSE)

```{include} ../README.md
:relative-docs: docs/
:relative-images:
:start-after: <!-- docs:start -->
:end-before: <!-- figure:start -->
```

% Drawn by figures/make_tour.py from a cptp solve; one copy per colour mode.

```{figure} figures/tour-light.svg
:figclass: only-light
:align: center
:width: 420px
:alt: Customers scattered around a depot, sized by profit; the optimal tour visits a group of them to one side of the depot, and the rest are faded.

The optimal tour of `E-n76-k7_a` (Roberti Set 3) from the depot (the square):
of 75 customers, sized by profit, it visits the 11 worth their travel cost
within the vehicle's capacity.
```

```{figure} figures/tour-dark.svg
:figclass: only-dark
:align: center
:width: 420px
:alt: Customers scattered around a depot, sized by profit; the optimal tour visits a group of them to one side of the depot, and the rest are faded.

The optimal tour of `E-n76-k7_a` (Roberti Set 3) from the depot (the square):
of 75 customers, sized by profit, it visits the 11 worth their travel cost
within the vehicle's capacity.
```

```{include} ../README.md
:relative-docs: docs/
:relative-images:
:start-after: <!-- figure:end -->
```

```{toctree}
:hidden:

quickref
options
results
method
cpp
Python reference <autoapi/cptp/index>
```
