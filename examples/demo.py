"""Generate figures for the README: python examples/demo.py"""
from pathlib import Path

from hcp_generator import ELEMENTS, generate_hcp
from hcp_generator.visualise import plot_structure

out = Path(__file__).resolve().parent.parent / "docs" / "screenshots"
out.mkdir(parents=True, exist_ok=True)

pos, box = generate_hcp(a=1.0, reps=(4, 3, 3))
plot_structure(pos, box, save=str(out / "hcp_ideal.png"), show=False)

a, c = ELEMENTS["Zn"]
pos, box = generate_hcp(a=a, c_over_a=c / a, reps=(4, 3, 3))
plot_structure(
    pos, box, tol=0.12,
    title="Zn (c/a = 1.856): 6 + 6 neighbours, needs tol = 12%",
    save=str(out / "hcp_zinc.png"), show=False,
)
print("saved figures to", out)
