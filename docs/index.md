# agrometeorologiapy

Agrometeorology formulas in Python: solar radiation and relative sunshine
duration, air temperature and humidity, radiation balance, evapotranspiration,
growing degree days, soil water balance, climate classification and potential
and attainable crop yield (FAO Agro-Ecological Zone model).

Terms and symbols follow FAO-56 (Allen et al., 1998) wherever they exist.
Every function is available in two languages over a single implementation:

```python
from agrometeorologiapy import en as agm   # English API (the core)
import agrometeorologiapy as amp           # Portuguese API

agm.relative_sunshine_duration(Rs=22.5, Ra=42.98, lat=-24.86)   # 0.501
amp.relacao_n_N(Qg=22.5, Qo=42.98, lat=-24.86)                  # 0.501
```

## Installation

```bash
pip install agrometeorologiapy
```

## Where to go next

- **Tutorial** — a guided tour of every function, ready to run in Google
  Colab: [English](https://colab.research.google.com/github/fcoliveira-utfpr/agrometeorologiapy/blob/main/examples/tutorial_colab_en.ipynb)
  · [Português](https://colab.research.google.com/github/fcoliveira-utfpr/agrometeorologiapy/blob/main/examples/tutorial_colab.ipynb).
- **API reference** — every function, parameter and unit, generated from the
  docstrings: [English API](api/en/radiation.md) · [API em português](api/pt/radiacao.md).
- **Formulas** — the equations behind each function:
  [English](https://github.com/fcoliveira-utfpr/agrometeorologiapy/blob/main/docs/FORMULAS.en.md)
  · [Português](https://github.com/fcoliveira-utfpr/agrometeorologiapy/blob/main/docs/FORMULAS.md).
- **Name mapping** between the two APIs: [pt ↔ en](API_PT_EN.md).

## How to cite

See [`CITATION.cff`](https://github.com/fcoliveira-utfpr/agrometeorologiapy/blob/main/CITATION.cff)
or "Cite this repository" on GitHub.
