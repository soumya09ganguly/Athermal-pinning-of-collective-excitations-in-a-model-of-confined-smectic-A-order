"""Independent trajectory invariants and CLI contracts; standard library only.

Run ``python tests/test_dynamics_driver.py`` after building ``fk_dynamics``, or
pass ``--binary /path/to/fk_dynamics`` to check another build (e.g. sanitizers).
These checks use exact free-chain motion and the analytic commensurate spectrum,
not the driver's force/energy routines as the expected-answer implementation.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import struct
import subprocess
import tempfile


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=Path,
                        default=Path(__file__).resolve().parents[1] / "build/fk_dynamics")
    args = parser.parse_args()
    binary = str(args.binary.resolve())
    checks = []
    with tempfile.TemporaryDirectory(prefix="fk-dynamics-driver-check-") as temporary:
        work = Path(temporary)
        valid = work / "initial.csv"
        valid.write_text("index,u,v\n0,0.125,0.25\n1,0.125,0.25\n", encoding="ascii")
        sequence = 0

        def invoke(change=None, text=None, expected=0):
            nonlocal sequence
            sequence += 1
            output = work / f"run{sequence:03d}"
            output.mkdir()
            source = valid
            if text is not None:
                source = work / f"input{sequence:03d}.csv"
                source.write_text(text, encoding="ascii")
            cli = ["--n", "2", "--j", "0", "--g", "0", "--dt", "0.125",
                   "--steps", "16", "--save-every", "4", "--method", "rk4",
                   "--input", str(source), "--output", str(output)]
            if change is not None:
                cli = change(cli, output)
            proc = subprocess.run([binary, *cli], capture_output=True, text=True)
            assert proc.returncode == expected, (cli, proc.returncode, proc.stderr)
            return output, cli

        for method in ("rk4", "verlet"):
            def set_method(cli, output, method=method):
                cli[cli.index("--method") + 1] = method
                return cli
            output, cli = invoke(change=set_method)
            metadata = json.loads((output / "result.json").read_text())
            assert metadata["success"] and metadata["frames"] == 5
            raw = (output / "trajectory.bin").read_bytes()
            assert len(raw) == 5 * 2 * 2 * 8
            endian = "<" if metadata["trajectory"]["byte_order"] == "little" else ">"
            data = struct.unpack(f"{endian}{len(raw)//8}d", raw)
            for frame in range(5):
                for site in range(2):
                    u, v = data[4*frame + 2*site:4*frame + 2*site + 2]
                    assert abs(u - (0.125 + 0.25 * (0.5*frame))) < 1e-14
                    assert v == 0.25
            rows = list(csv.DictReader((output / "diagnostics.csv").open()))
            assert [float(row["time"]) for row in rows] == [0, 0.5, 1, 1.5, 2]
            assert all(float(row["total"]) == 0.0625 for row in rows)
            checks.append(f"{method}: ballistic trajectory, frames, energies and metadata")
            sentinel = raw
            repeat = subprocess.run([binary, *cli], capture_output=True, text=True)
            assert repeat.returncode == 1
            assert (output / "trajectory.bin").read_bytes() == sentinel
            checks.append(f"{method}: repeat run refuses overwrite")

        def harmonic(cli, output):
            for key, value in {"--dt": "0.01", "--steps": "100", "--save-every": "10"}.items():
                cli[cli.index(key) + 1] = value
            return cli
        output, _ = invoke(change=harmonic, text="index,u,v\n0,0.001,0\n1,-0.001,0\n")
        raw = (output / "trajectory.bin").read_bytes()
        metadata = json.loads((output / "result.json").read_text())
        endian = "<" if metadata["trajectory"]["byte_order"] == "little" else ">"
        u, v, other_u, other_v = struct.unpack(f"{endian}4d", raw[-32:])
        assert abs(u - 0.001*math.cos(2)) < 3e-12
        assert abs(v + 0.002*math.sin(2)) < 6e-12
        assert abs(u + other_u) < 1e-15 and abs(v + other_v) < 1e-15
        checks.append("N=2 two-spring harmonic motion has correct frequency 2")

        def read_trajectory(output):
            metadata = json.loads((output / "result.json").read_text())
            description = metadata["trajectory"]
            assert metadata["success"] is True
            assert metadata["completed_steps"] == metadata["requested_steps"]
            assert description["dtype"] == "float64"
            assert description["byte_order"] in ("little", "big")
            assert description["order"] == "C" and description["header_bytes"] == 0
            assert description["columns"] == ["u", "v"]
            assert description["shape"] == [metadata["frames"], metadata["n"], 2]
            assert metadata["frames"] == 1 + metadata["requested_steps"] // metadata["save_every"]
            assert metadata["periods"] == metadata["n"] + metadata["j"]
            assert math.isclose(metadata["sample_interval"],
                                metadata["dt"] * metadata["save_every"], rel_tol=1e-15)
            assert math.isclose(metadata["final_time"],
                                metadata["dt"] * metadata["completed_steps"], rel_tol=1e-15)
            raw = (output / description["file"]).read_bytes()
            count = math.prod(description["shape"])
            assert len(raw) == count * 8
            endian = "<" if description["byte_order"] == "little" else ">"
            values = struct.unpack(f"{endian}{count}d", raw)
            width = 2 * metadata["n"]
            return metadata, [values[i:i + width] for i in range(0, count, width)]

        # A uniform strain j/N plus uniform velocity solves the twisted free
        # chain exactly. Unlike j=0 alone, this tests both boundary bonds.
        n, j, speed, offset = 17, 3, 0.25, 0.125
        initial = "index,u,v\n" + "".join(
            f"{i},{offset + j*i/n:.17g},{speed:.17g}\n" for i in range(n))
        for method in ("rk4", "verlet"):
            def twisted(cli, output, method=method):
                for key, value in {"--n": str(n), "--j": str(j),
                                   "--method": method}.items():
                    cli[cli.index(key) + 1] = value
                return cli
            output, _ = invoke(change=twisted, text=initial)
            metadata, frames = read_trajectory(output)
            for frame_index, frame in enumerate(frames):
                time = frame_index * metadata["sample_interval"]
                for site in range(n):
                    assert abs(frame[2*site] - (offset + j*site/n + speed*time)) < 5e-14
                    assert abs(frame[2*site + 1] - speed) < 5e-14
            rows = list(csv.DictReader((output / "diagnostics.csv").open()))
            exact_energy = j*j/(2*n) + n*speed*speed/2
            assert all(abs(float(row["total"]) - exact_energy) < 3e-14 for row in rows)
            checks.append(f"{method}: exact translation in nonzero winding sector, binary metadata")

        # In a locked chain, the independent small-amplitude oracle is
        # Omega(Q)^2 = 4 sin(Q/2)^2 + 4*pi^2*g. Its substrate term makes this
        # distinct from the free-chain and N=2 spring-only checks above.
        n, mode, g, amplitude = 32, 4, 0.01, 1e-7
        q = 2*math.pi*mode/n
        shape = [math.cos(q*i) for i in range(n)]
        omega = math.sqrt(4*math.sin(q/2)**2 + 4*math.pi**2*g)
        initial = "index,u,v\n" + "".join(
            f"{i},{amplitude*shape[i]:.17g},0\n" for i in range(n))
        for method, relative_tolerance in (("rk4", 5e-9), ("verlet", 1e-4)):
            def commensurate(cli, output, method=method):
                for key, value in {"--n": str(n), "--g": str(g),
                                   "--dt": "0.01", "--steps": "1000",
                                   "--save-every": "10", "--method": method}.items():
                    cli[cli.index(key) + 1] = value
                return cli
            output, _ = invoke(change=commensurate, text=initial)
            metadata, frames = read_trajectory(output)
            denominator = sum(value*value for value in shape)
            for frame_index, frame in enumerate(frames):
                time = frame_index * metadata["sample_interval"]
                displacements = frame[::2]
                velocities = frame[1::2]
                projection = sum(u*e for u, e in zip(displacements, shape))/denominator
                velocity_projection = sum(v*e for v, e in zip(velocities, shape))/denominator
                assert abs(projection/amplitude - math.cos(omega*time)) < relative_tolerance
                assert abs(velocity_projection/(amplitude*omega) + math.sin(omega*time)) < relative_tolerance
                # Orthogonal leakage would expose ordering or coupled-stage
                # errors even if the single projected coordinate looked right.
                assert max(abs(u - projection*e) for u, e in zip(displacements, shape)) < 2e-18
            checks.append(f"{method}: commensurate infinitesimal mode follows analytic substrate-gapped frequency")

        invalid_values = {"--n": ["1", "2.5", "-2"], "--j": ["-2", "no"],
                          "--g": ["-1", "nan", "inf"], "--dt": ["0", "-1", "nan"],
                          "--steps": ["0", "15"], "--save-every": ["0", "3"],
                          "--method": ["bad"]}
        for key, values in invalid_values.items():
            for value in values:
                def change(cli, output, key=key, value=value):
                    cli[cli.index(key) + 1] = value
                    return cli
                output, _ = invoke(change=change, expected=1)
                assert not list(output.iterdir())
                checks.append(f"reject {key} {value}")
        for extra in (["--n", "2"], ["--unknown", "x"], ["--delta"]):
            output, _ = invoke(change=lambda cli, output, extra=extra: cli + extra, expected=1)
            assert not list(output.iterdir())
            checks.append(f"reject options {extra}")

        bad_csv = ["index,u\n0,0\n1,0\n", "index,u,v\n0,0,0\n",
                   "index,u,v\n1,0,0\n0,0,0\n", "index,u,v\n0,nan,0\n1,0,0\n",
                   "index,u,v\n0,0,0\n1,0,inf\n", "index,u,v\n0,0,0,1\n1,0,0\n",
                   "index,u,v\n0,0,0\n1,0,0\n2,0,0\n", "index,u,v\n0,0,0\n1,0,0\n\n",
                   "index,u,v\n0,0,0\n1,0,0\x00\n"]
        for i, text in enumerate(bad_csv):
            output, _ = invoke(text=text, expected=1)
            assert not list(output.iterdir())
            checks.append(f"reject malformed input CSV {i+1}")
        def occupied(cli, output):
            (output / "sentinel").write_text("preserve", encoding="ascii")
            return cli
        output, _ = invoke(change=occupied, expected=1)
        assert (output / "sentinel").read_text() == "preserve"
        checks.append("reject nonempty output directory without changing files")
    for check in checks:
        print(f"PASS {check}")
    print(f"{len(checks)}/{len(checks)} driver checks passed")


if __name__ == "__main__":
    main()
