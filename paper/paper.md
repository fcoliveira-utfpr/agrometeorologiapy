---
title: 'agrometeorologiapy: agrometeorology formulas in Python, from solar radiation to attainable crop yield, with English and Portuguese APIs'
tags:
  - Python
  - agrometeorology
  - FAO-56
  - evapotranspiration
  - water balance
  - climate classification
  - crop yield
authors:
  - name: Fabricio C. de Oliveira
    # TODO: add the ORCID, e.g. orcid: 0000-0000-0000-0000
    affiliation: 1
affiliations:
  - name: Universidade Tecnológica Federal do Paraná (UTFPR), Brazil
    index: 1
    ror: 002v2kq79
date: 24 October 2026
bibliography: paper.bib
---

<!--
DRAFT. Items marked TODO depend on information only the author has
(ORCID, publications and projects using the package, funding). Target length:
750-1750 words. Compile the PDF with the "Draft PDF" GitHub Action.
-->

# Summary

`agrometeorologiapy` is a Python package that implements the core
calculations of agrometeorology as a single, consistent toolkit: solar
geometry and radiation, air humidity, the surface radiation balance,
potential and reference evapotranspiration (Thornthwaite, Camargo,
Hargreaves-Samani [@hargreaves1985], Priestley-Taylor [@priestley1972] and
FAO Penman-Monteith), growing degree days, the
climatic and crop soil water balance, climate classification, and the
potential and attainable yield of crops by the FAO Agro-Ecological Zone
model. The functions follow the terminology and symbols of FAO Irrigation
and Drainage Paper 56 [@allen1998] wherever they exist, and the methods
taught in Brazilian agrometeorology courses [@pereira2002], so that a
whole analysis — from the extraterrestrial radiation of a day to the
climatic efficiency of a sowing date — can be written with one package.

Every function is implemented once, in an English core
(`agrometeorologiapy.en`), and exposed both with English names and with
Portuguese names at the top level of the package. The two APIs share the
implementation and give identical results, which lets the same code base
serve international research and teaching in Portuguese.

# Statement of need

Agrometeorological studies — agroclimatic zoning, sowing-date windows,
irrigation planning, yield gap analysis — chain many small formulas whose
outputs feed one another: day of the year → solar declination → sunset hour
angle → extraterrestrial radiation → solar radiation → net radiation →
evapotranspiration → water balance → water-limited yield. In practice these
chains are often re-implemented in spreadsheets or ad hoc scripts, with
variants of the same formula (units, sign conventions, empirical
coefficients) that are hard to audit and to reproduce.

`agrometeorologiapy` provides these building blocks as documented,
tested functions, each with its equation, units and source in the
documentation, and with the constants and tabulated values exposed as
parameters with the usual defaults (e.g. the Angstrom coefficients, the
harvest index or the product moisture). Its target users are researchers
and students in agronomy, agricultural engineering and environmental
sciences who need transparent implementations that can be checked against
the textbook, and who often work with gridded climate data such as the
Brazilian Daily Weather Gridded Data [@xavier2022].

# State of the field

Several open-source packages cover parts of this workflow. PyEt
[@vremec2024] and PyETo [@pyeto] in Python, and the Evapotranspiration
package in R [@guo2016], implement potential and reference
evapotranspiration methods; PyEt in particular offers a broad set of
benchmarked methods for time series and grids. ClimClass [@eccel2014]
provides climate classifications and the Thornthwaite water balance in R.
Crop models such as AquaCrop-OS [@foster2017] simulate crop growth and
water productivity in detail, but require crop and soil parametrizations
that go beyond the classical agrometeorological indices.

`agrometeorologiapy` does not aim to replace these tools. Its contribution
is to bring together, in one Python package and with one terminology, the
sequence of methods used in agrometeorology teaching and in applied
studies in Brazil and other tropical regions, several of which are not
available in Python: the cyclic monthly water balance of Thornthwaite &
Mather [@thornthwaite1955] with an equilibrium initial storage; the crop
water balance with the water requirement satisfaction index [@frere1979];
the climate classifications of Köppen-Geiger [@kottek2006; @alvares2013],
Thornthwaite [@thornthwaite1948], Camargo modified by Maluf
[@aparecido2016] and the Holdridge life zones, assigned by the nearest
hexagon of the original chart [@holdridge1967; @lugo1999], for single sites and for
whole rasters; sowing and maturity dates from accumulated growing degree
days; and the FAO Agro-Ecological Zone model [@doorenbos1979], with
potential yield accumulated over daily, dekadal or monthly periods and
attainable yield penalized phase by phase [@battisti2013], named after the
yield gap literature [@vanittersum2013]. It also offers its API in two
languages, which, to our knowledge, no other package in the field does.

# Software design

The package is organized in two layers. The core, `agrometeorologiapy.en`,
contains fourteen modules (radiation, temperature, humidity, energy,
evapotranspiration, degree days, water balance, climate classification,
crop yield, precipitation, climate risk, model evaluation, crop season and
weather data) written with NumPy and pandas. Functions accept scalars, NumPy
arrays or pandas Series where the formula allows, and the climate
classifications and the climatic water balance have `_grid` versions that
take arrays of shape `(12, ...)`, so that every pixel of a raster with the
monthly climate normal is processed at once.

The Portuguese API is a thin translation layer. For each function, a
Portuguese module declares only its name, the mapping of parameter names,
string options and DataFrame columns, and its Portuguese docstring; a small
translator builds a wrapper with a Portuguese signature that renames the
arguments, calls the English function and translates the result back
(column names, dictionary keys, text descriptions and printed messages).
This keeps a single implementation, while `help()`, signatures and
documentation are native in each language. Automated tests check that the
two APIs have a one-to-one correspondence of 94 functions with matching
signatures, and the Portuguese API was verified call by call against the
results of the release that preceded the English core.

Correctness is checked by worked examples from the reference literature and
from course material (for example, the extraterrestrial radiation and
Hargreaves solar radiation of a given day, the temperature corrections of
the Agro-Ecological Zone model, and the potential and attainable yield of
a worked course example), run as unit tests and doctests in continuous
integration on Python 3.10 to 3.12 with NumPy 1 and 2. The documentation
includes the formula, variables and units of every function, an API
reference generated from the docstrings, and a guided tutorial, in English
and in Portuguese, that runs every function on a single coherent scenario
in Google Colab.

# Research impact statement

`agrometeorologiapy` is used in undergraduate and graduate agrometeorology
courses at UTFPR, where students run complete analyses with it: radiation
and evapotranspiration from gridded daily data, water balances, climate
classification of municipalities and, in course projects, the potential
and attainable yield and climatic efficiency of soybean, maize, wheat, bean
and sunflower for different sowing dates in Paraná, Brazil.

<!--
TODO (required by JOSS: evidence of research use): list the theses,
dissertations, papers, conference abstracts or research projects that use the
package, with references in paper.bib, and any external users or
integrations. Teaching use alone may not be enough.
-->

# AI usage disclosure

<!-- TODO: the author must review and confirm this statement. -->

Generative AI was used in the development of this software and paper.
Claude Code (Anthropic; model Claude Opus 5.5) assisted in: refactoring the
package into the English core and the Portuguese translation layer; writing
and translating docstrings and documentation; writing tests, including the
call-by-call comparison of the Portuguese API with the previous release;
searching and checking references; and drafting this paper. The author
defined the scope, the methods and their references, the naming
conventions, and the design decisions, reviewed all generated code and
text, and validated the results against the reference literature and
course material.

# Acknowledgements

<!-- TODO: funding sources (or state that there was no specific funding),
and colleagues or students who contributed. -->

# References
