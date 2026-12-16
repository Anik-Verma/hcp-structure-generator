# HCP Crystal Structure Generator

Generate hexagonal close-packed (HCP) crystal structures in Python, find nearest
neighbours, verify the coordination number and visualise the result in 3D.

[![CI](https://github.com/YOUR_USERNAME/hcp-structure-generator/actions/workflows/ci.yml/badge.svg)](https://github.com/YOUR_USERNAME/hcp-structure-generator/actions)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/Python-%3E%3D3.10-blue.svg)](pyproject.toml)

![Ideal HCP with the 12 nearest neighbours of one atom](docs/screenshots/hcp_ideal.png)

## Features

- **Generate** HCP atomic coordinates from `a` and `c/a` (or a built-in element: Mg, Ti, Zn, Co, Zr)
- **Calculate** interatomic distances with periodic boundary conditions
- **Identify** the nearest-neighbour shell of any atom
- **Verify** coordination number (12 for ideal HCP)
- **Visualise** in 3D: A/B stacking layers, neighbour bonds, supercell box
- **Export** to extended XYZ for OVITO / VESTA / ASE

## The crystallography

| Item | Value |
|------|-------|
| Lattice vectors | a1 = (a, 0, 0), a2 = (-a/2, a sqrt(3)/2, 0), a3 = (0, 0, c) |
| Basis (fractional) | (0, 0, 0) and (1/3, 2/3, 1/2) |
| Ideal c/a | sqrt(8/3) = 1.633 |
| Nearest-neighbour distance | a (ideal) |
| Coordination number | 12 = 6 in-plane + 3 above + 3 below |

The code uses the equivalent 4-atom **orthohexagonal cell** (a, a sqrt(3), c), which is
orthogonal, so a periodic `scipy.spatial.cKDTree` search works directly and every atom
is a "bulk" atom (no surface effects).

## Real metals are not ideal

For real metals c/a differs from 1.633, so the 12 neighbours split into two shells
(6 in-plane at distance a, 6 out-of-plane at a different distance).
Zinc (c/a = 1.856) is strongly distorted: out-of-plane neighbours are about 9% further away,
so a 5% first-shell tolerance finds only CN = 6, and about 12% is needed to recover CN = 12.

![Zinc first shell](docs/screenshots/hcp_zinc.png)

```text
$ hcp-gen --element Zn --tol 0.12
first shell of atom 0      : {2.665: 6, 2.913: 6}
CN = 12 verified
```

## Install

```bash
git clone https://github.com/YOUR_USERNAME/hcp-structure-generator.git
cd hcp-structure-generator
python -m venv .venv && source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -e ".[dev]"
```

## Usage

### Command line

```bash
hcp-gen                               # ideal HCP, prints CN summary
hcp-gen --element Mg --plot           # real magnesium, interactive 3D plot
hcp-gen --element Zn --tol 0.12       # zinc needs a wider first-shell tolerance
hcp-gen --reps 5 4 4 --save out.png   # bigger supercell, save the figure
hcp-gen --element Ti --xyz ti.xyz     # export atoms
```

### Python

```python
from hcp_generator import generate_hcp, coordination_numbers, shell_summary
from hcp_generator.visualise import plot_structure

positions, box = generate_hcp(a=3.209, c_over_a=5.211 / 3.209, reps=(4, 3, 3))
cn, d_nn = coordination_numbers(positions, box, tol=0.05)
print(len(positions), d_nn, set(cn.tolist()))
print(shell_summary(positions, box, index=0))
plot_structure(positions, box)
```

## Project layout

```
src/hcp_generator/
  lattice.py      # generate_hcp, ELEMENTS
  neighbours.py   # distances, neighbour shell, coordination number
  visualise.py    # 3D matplotlib plot
  export.py       # extended-XYZ writer
  cli.py          # hcp-gen command
tests/            # pytest suite
examples/demo.py  # regenerates the README figures
```

## Tests

```bash
pytest -q
python examples/demo.py   # regenerate docs/screenshots
```

## Notes and limits

- Supercell edges must exceed twice the neighbour cutoff, otherwise a `ValueError` asks you to increase `reps`.
- Lattice parameters in `ELEMENTS` are approximate room-temperature values in angstrom.
- Only HCP; FCC/BCC and defects are out of scope for v0.1.

## License

MIT. See [LICENSE](LICENSE).
