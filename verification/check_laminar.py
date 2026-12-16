#!/usr/bin/env python3
"""Check Thwaites flat-plate and stagnation solutions with the production CLI."""
import csv, os
import math
import pathlib
import subprocess
import tempfile

exe = pathlib.Path(os.environ.get("PIPEFLOW_BUILD", pathlib.Path(__file__).resolve().parents[1] / "build-local")) / "airfoil"
with tempfile.TemporaryDirectory() as directory:
    root = pathlib.Path(directory)
    for label, points in (
        ("flat", [(0, 0, 1), (0.5, 0.5, 1), (1, 1, 1)]),
        ("stagnation", [(0, 0, 0), (0.5, 0.5, 0.5), (1, 1, 1)]),
    ):
        source, output = root / "edge.csv", root / "out.csv"
        with source.open("w") as stream:
            stream.write("x,s,u\n")
            for point in points:
                stream.write(",".join(map(str, point)) + "\n")
        subprocess.run([exe, source, "1000000", output], check=True)
        with output.open() as stream:
            rows = list(csv.DictReader(stream))
        last = rows[-1]
        theta = float(last["theta_over_c"])
        expected = math.sqrt((0.45 if label == "flat" else 0.075) / 1e6)
        assert abs(theta / expected - 1) < 1e-7, (label, theta, expected)
        if label == "stagnation":
            assert abs(float(last["lambda"]) - 0.075) < 1e-8
        print(label, "theta/c", theta, "expected", expected)
