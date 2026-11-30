```{include} ../README.md
:relative-docs: docs/
:relative-images:
:end-before: <!-- docs/index.md leaves out the docs badge -->
```

```{include} ../README.md
:relative-docs: docs/
:relative-images:
:start-after: <!-- docs badge ends -->
:end-before: <!-- docs/index.md puts the docs site's problem figure here. -->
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
:start-after: <!-- docs/index.md puts the docs site's problem figure here. -->
```

```{toctree}
:hidden:

options
results
development
cpp
autoapi/cptp/index
```
