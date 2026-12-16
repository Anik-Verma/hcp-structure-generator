import matplotlib

matplotlib.use("Agg")

from hcp_generator import generate_hcp, write_xyz
from hcp_generator.cli import main
from hcp_generator.visualise import plot_structure


def test_plot_saves_png(tmp_path):
    pos, box = generate_hcp()
    out = tmp_path / "hcp.png"
    plot_structure(pos, box, save=str(out), show=False)
    assert out.exists() and out.stat().st_size > 0


def test_xyz_export(tmp_path):
    pos, box = generate_hcp(reps=(3, 2, 2))
    out = tmp_path / "hcp.xyz"
    write_xyz(out, pos, box, "Mg")
    lines = out.read_text().splitlines()
    assert int(lines[0]) == len(pos)
    assert len(lines) == len(pos) + 2


def test_cli_ideal_returns_zero(capsys):
    assert main([]) == 0
    assert "CN = 12 verified" in capsys.readouterr().out


def test_cli_zinc_default_tolerance_fails(capsys):
    assert main(["--element", "Zn"]) == 1
    assert main(["--element", "Zn", "--tol", "0.12"]) == 0
