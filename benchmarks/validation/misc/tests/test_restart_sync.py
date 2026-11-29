import json
import os
import subprocess

import pytest


def _sponge_bin():
    sponge_bin = os.environ.get("SPONGE_BIN", "SPONGE")
    if os.sep in sponge_bin and not os.path.isabs(sponge_bin):
        sponge_bin = os.path.abspath(sponge_bin)
    return sponge_bin


def _write_analytic_nve(tmp_path, *, trajectory_interval=100):
    tmp_path.joinpath("mass.txt").write_text("2\n12\n12\n", encoding="utf-8")
    tmp_path.joinpath("charge.txt").write_text("2\n0\n0\n", encoding="utf-8")
    tmp_path.joinpath("coordinate.txt").write_text(
        "2 11.25\n5 5 5\n6.4 5 5\n1000 1000 1000\n90 90 90\n", encoding="utf-8"
    )
    tmp_path.joinpath("velocity.txt").write_text(
        "2\n0 0 0\n1.2 0 0\n", encoding="utf-8"
    )
    settings = {
        "md_name": "restart_sync",
        "mode": "nve",
        "step_limit": 9,
        "dt": 0.01,
        "pbc": False,
        "cutoff": 8.0,
        "PM.MPI_size": 0,
        "mass_in_file": "mass.txt",
        "charge_in_file": "charge.txt",
        "coordinate_in_file": "coordinate.txt",
        "velocity_in_file": "velocity.txt",
        "crd": "traj.dat",
        "box": "traj_box.dat",
        "vel": "traj_vel.dat",
        "mdout": "mdout.txt",
        "rst": "periodic",
        "print_zeroth_frame": True,
        "write_mdout_interval": 1,
        "write_information_interval": 1,
        "write_trajectory_interval": trajectory_interval,
        "write_restart_file_interval": 1,
        "max_restart_export_count": 16,
    }
    tmp_path.joinpath("mdin.spg.toml").write_text(
        "\n".join(
            f"{key} = {json.dumps(value)}" for key, value in settings.items()
        )
        + "\n",
        encoding="utf-8",
    )
    result = subprocess.run(
        [_sponge_bin(), "-mdin", "mdin.spg.toml"],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=False,
        timeout=120,
    )
    assert result.returncode == 0, result.stdout + result.stderr


def _assert_legacy_restarts_match_analytic_nve(tmp_path):
    restarts = {}
    for path in tmp_path.glob("*_coordinate.txt"):
        lines = path.read_text(encoding="utf-8").splitlines()
        step = int(lines[0].split()[2])
        restarts[step] = (path, lines)
    assert len(restarts) == 9, [path.name for path in tmp_path.iterdir()]
    for step, (path, lines) in restarts.items():
        time_ps = float(lines[0].split()[1])
        coordinates = [
            float(value) for line in lines[1:3] for value in line.split()
        ]
        expected_x = 6.4 + (time_ps - 11.25) * 20.455 * 1.2
        assert coordinates == pytest.approx(
            (5.0, 5.0, 5.0, expected_x, 5.0, 5.0), abs=2.0e-6
        ), path
        velocity_path = path.with_name(
            path.name.replace("_coordinate.txt", "_velocity.txt")
        )
        velocity_lines = velocity_path.read_text(encoding="utf-8").splitlines()
        assert int(velocity_lines[0].split()[2]) == step
        velocities = [
            float(value)
            for line in velocity_lines[1:3]
            for value in line.split()
        ]
        assert velocities == pytest.approx(
            (0.0, 0.0, 0.0, 1.2, 0.0, 0.0), abs=1.0e-7
        )


def test_periodic_restart_matches_analytic_nve_without_trajectory_output(
    tmp_path,
):
    _write_analytic_nve(tmp_path, trajectory_interval=100)
    _assert_legacy_restarts_match_analytic_nve(tmp_path)


def test_restart_refreshes_state_when_step_already_synchronized_by_trajectory(
    tmp_path,
):
    _write_analytic_nve(tmp_path, trajectory_interval=1)
    _assert_legacy_restarts_match_analytic_nve(tmp_path)
