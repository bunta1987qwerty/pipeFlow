#!/usr/bin/env python3
"""Exercise transition ordering, guards, and output lifecycle through the CLI."""
import csv
import os
import subprocess
import tempfile
from pathlib import Path

root = Path(__file__).resolve().parents[1]
BUILD = Path(os.environ.get("PIPEFLOW_BUILD", root / "build-local"))   # ctest sets it to its build tree
exe = BUILD / "airfoil"

def run(*args, env=None):
    return subprocess.run([exe, *map(str, args)], text=True, capture_output=True, env=env)

with tempfile.TemporaryDirectory() as directory:
    temp = Path(directory)
    edge = temp / "edge.csv"
    edge.write_text("x,s,u\n0,0,1\n0.5,0.5,1\n1,1,1\n")
    output = temp / "profile.csv"

    natural = run(edge, "20000000", output, ".9")
    assert natural.returncode == 0 and "transition=cebeci_smith" in natural.stderr
    with output.open() as stream:
        laminar = list(csv.DictReader(stream))
    with Path(str(output) + ".turbulent.csv").open() as stream:
        turbulent = list(csv.DictReader(stream))
    assert float(laminar[-1]["x_over_c"]) < .9
    assert abs(float(laminar[-1]["theta_over_c"]) - float(turbulent[0]["theta_over_c"])) < 1e-12
    assert "turbulent_status=edge_data_end" in natural.stderr
    range_warning = "warning=natural_transition_outside_nasa_vape_re_s_range"
    assert range_warning not in natural.stderr
    # An intentionally seeded synthetic state creates a natural crossing far
    # below the documented Re_s range; it is not a physical validation case.
    low_range_env = os.environ.copy()
    low_range_env["PIPEFLOW_INITIAL_THETA_OVER_C"] = "0.5"
    low_range = run(edge, "10000", output, env=low_range_env)
    assert low_range.returncode == 0 and "transition=cebeci_smith" in low_range.stderr
    assert range_warning in low_range.stderr
    forced_low = run(edge, "10000", output, "0", env=low_range_env)
    assert forced_low.returncode == 0 and "transition=forced_trip" in forced_low.stderr
    assert range_warning not in forced_low.stderr

    forced = run(edge, "2000000", output, ".1")
    assert forced.returncode == 0 and "transition=forced_trip" in forced.stderr
    assert "x_over_c=0.1" in forced.stderr
    green_env = os.environ.copy()
    green_env["PIPEFLOW_TURBULENT_FRICTION"] = "green"
    green = run(edge, "2000000", output, ".1", env=green_env)
    assert green.returncode == 0 and "turbulent_skin_friction=green" in green.stderr
    assert "warning=green_reference_fit_outside_5000_to_500000" in green.stderr
    green_env["PIPEFLOW_TURBULENT_FRICTION"] = "invalid"
    invalid_green = run(edge, "2000000", output, ".1", env=green_env)
    assert invalid_green.returncode != 0 and "PIPEFLOW_TURBULENT_FRICTION" in invalid_green.stderr
    # The s-based march can follow a contour whose x coordinate folds back,
    # but a prescribed x/c trip would have multiple possible locations.
    folded = temp / 'folded.csv'
    folded.write_text('x,s,u\n0,0,1\n.4,.4,1\n.3,.5,1\n.8,1,1\n1,1.2,1\n')
    unforced = run(folded,'20000',output)
    assert unforced.returncode == 0 and 'warning=nonmonotone_downstream_x_over_c' in unforced.stderr
    before = output.read_bytes()
    ambiguous_trip = run(folded,'20000',output,'.35')
    assert ambiguous_trip.returncode != 0 and 'Trip x/c is ambiguous' in ambiguous_trip.stderr
    assert output.read_bytes() == before
    plateau = temp / 'plateau.csv'
    plateau.write_text('x,s,u\n0,0,1\n.5,.5,1\n.5,.6,1\n1,1.1,1\n')
    ambiguous_plateau = run(plateau,'20000',output,'.5')
    assert ambiguous_plateau.returncode != 0 and 'Trip x/c is ambiguous' in ambiguous_plateau.stderr
    assert output.read_bytes() == before
    # Missing forced-trip locations must be rejected for every bubble mode.
    # In particular --bubble-restart previously hid this configuration error
    # when the laminar layer remained attached to the end of a short input.
    short_edge = temp / 'short_edge.csv'
    short_edge.write_text('x,s,u\n0,0,1\n.1,.1,1\n.2,.2,1\n')
    before = output.read_bytes()
    for options in ((), ('--bubble-restart',), ('--horton-restart',)):
        missing = run(short_edge, '100000', output, '.8', *options)
        assert missing.returncode != 0 and 'Trip is outside the downstream edge data' in missing.stderr
        assert output.read_bytes() == before
    coarse = os.environ.copy()
    coarse["PIPEFLOW_MAX_STEP"] = ".02"
    forced = run(edge, "2000000", output, ".103", env=coarse)
    assert forced.returncode == 0 and "transition=forced_trip" in forced.stderr
    with output.open() as stream:
        laminar = list(csv.DictReader(stream))
    with Path(str(output) + ".turbulent.csv").open() as stream:
        turbulent = list(csv.DictReader(stream))
    assert abs(float(laminar[-1]["x_over_c"])-.103) < 1e-12
    assert abs(float(turbulent[0]["x_over_c"])-.103) < 1e-12
    assert abs(float(laminar[-1]["theta_over_c"])-float(turbulent[0]["theta_over_c"])) < 1e-12
    natural_coarse = run(edge, "20000000", output, env=coarse)
    assert natural_coarse.returncode == 0 and "transition=cebeci_smith" in natural_coarse.stderr
    with output.open() as stream:
        natural_x = float(list(csv.DictReader(stream))[-1]["x_over_c"])
    # This trip is in the same grid interval as the discrete natural event.
    earlier = run(edge, "20000000", output, str(natural_x-.005), env=coarse)
    assert earlier.returncode == 0 and "transition=forced_trip" in earlier.stderr
    # A coarse step cannot reliably order transition and separation in this
    # constructed adverse-gradient profile. With a finer step, the two
    # Reynolds numbers exercise opposite resolved outcomes.
    near_events = temp / "near_events.csv"
    near_events.write_text("x,s,u\n0,0,1\n.5,.5,1\n.8,.8,.8\n1,1,.7\n")
    for reynolds, expected in (("2190000", "transition=none_before_laminar_endpoint"),
                               ("2290000", "transition=cebeci_smith")):
        ambiguous = run(near_events, reynolds, output, env=coarse)
        assert ambiguous.returncode != 0 and "share a numerical interval" in ambiguous.stderr
        fine = os.environ.copy()
        fine["PIPEFLOW_MAX_STEP"] = ".0025"
        resolved = run(near_events, reynolds, output, env=fine)
        assert resolved.returncode == 0 and expected in resolved.stderr, resolved.stderr
        if reynolds == "2190000":
            assert "status=laminar_separation" in resolved.stderr
    strong_acceleration = temp / "strong_acceleration.csv"
    strong_acceleration.write_text("x,s,u\n0,0,1\n.5,.5,1\n.51,.51,2\n1,1,2\n")
    extrapolated = run(strong_acceleration, "100000", output)
    assert extrapolated.returncode == 0
    assert "warning=thwaites_shape_fit_extrapolated_above_lambda_0.1" in extrapolated.stderr
    # The quartic laminar closure would leave its valid range in the sharp
    # favorable gradient downstream. That region is already turbulent in
    # these two runs, so it must not be marched with the laminar closure.
    later_accel = temp / "later_accel.csv"
    later_accel.write_text("x,s,u\n0,0,1\n.2,.2,1\n.201,.201,1.02\n1,1,1.02\n")
    quartic = os.environ.copy()
    quartic["PIPEFLOW_LAMINAR_MODEL"] = "pohlhausen"
    natural_first = run(later_accel, "20000000", output, env=quartic)
    assert natural_first.returncode == 0 and "transition=cebeci_smith" in natural_first.stderr, natural_first.stderr
    forced_first = run(later_accel, "20000000", output, ".03", env=quartic)
    assert forced_first.returncode == 0 and "transition=forced_trip" in forced_first.stderr, forced_first.stderr
    with output.open() as stream:
        assert abs(float(list(csv.DictReader(stream))[-1]["x_over_c"])-.03) < 1e-12
    # On a flat plate, Thwaites gives theta^2=.45*s/Re. Independently
    # solve the correlation in Re_s to check the event and grid convergence.
    def flat_residual(rx):
        return (.45*rx)**.5 - 1.174*(1+22400/rx)*rx**.46
    lo, hi = 1e4, 1e8
    assert flat_residual(lo) < 0 < flat_residual(hi)
    for _ in range(100):
        mid = (lo+hi)/2
        if flat_residual(mid) < 0: lo = mid
        else: hi = mid
    exact_x = (lo+hi)/(2*20000000)
    errors = []
    for step in (.02, .01, .005, .0025):
        env = os.environ.copy()
        env["PIPEFLOW_MAX_STEP"] = str(step)
        natural = run(edge, "20000000", output, env=env)
        assert natural.returncode == 0 and "transition=cebeci_smith" in natural.stderr
        with output.open() as stream:
            laminar = list(csv.DictReader(stream))
        with Path(str(output) + ".turbulent.csv").open() as stream:
            turbulent = list(csv.DictReader(stream))
        event = laminar[-1]
        s = float(event["s_over_c"])
        theta = float(event["theta_over_c"])
        u = float(event["ue_over_uinf"])
        rx = 20000000*u*s
        residual = 20000000*u*theta-1.174*(1+22400/rx)*rx**.46
        assert abs(residual) < 1e-6
        assert abs(float(turbulent[0]["s_over_c"])-s) < 1e-12
        assert abs(float(turbulent[0]["theta_over_c"])-theta) < 1e-12
        errors.append(abs(s-exact_x))
    assert errors[-1] < errors[0] and errors[-1] < 1e-4, (exact_x, errors)

    stale = Path(str(output) + ".turbulent.csv")
    no_transition = run(edge, "100000", output)
    assert no_transition.returncode == 0 and not stale.exists()

    # A non-file turbulent destination must not destroy an existing laminar
    # profile or remove the directory, regardless of whether a new turbulent
    # branch is generated. Staged temporary directories must be cleaned up.
    output.write_text("previous complete profile\n")
    stale.mkdir()
    for re in ("100000", "20000000"):
        invalid_destination = run(edge, re, output)
        assert invalid_destination.returncode != 0
        assert "not a regular file" in invalid_destination.stderr
        assert "warning=output_files_may_be_stale_or_partial" in invalid_destination.stderr
        assert output.read_text() == "previous complete profile\n" and stale.is_dir()
        assert not list(temp.glob(".*.stage-*"))
    stale.rmdir()

    env = os.environ.copy()
    env["PIPEFLOW_MAX_STEP"] = "-1"
    invalid = run(edge, "2000000", output, env=env)
    assert invalid.returncode != 0 and "PIPEFLOW_MAX_STEP" in invalid.stderr
    assert "warning=output_files_may_be_stale_or_partial" in invalid.stderr

    env["PIPEFLOW_MAX_STEP"] = "1e-15"
    oversized = run(edge, "2000000", output, env=env)
    assert oversized.returncode != 0 and "Refined edge exceeds" in oversized.stderr

    bad_edge = temp / "bad.csv"
    bad_edge.write_text("x,s,u\n0,0,1\n.5,.5,1\n.6,.5,1\n")
    invalid = run(bad_edge, "2000000", output)
    assert invalid.returncode != 0 and "Invalid edge flow at line 4" in invalid.stderr
    bad_edge.write_text("x,s,u\n0,0,1\n.5,.5,1\n1,.6,1\n")
    invalid = run(bad_edge, "2000000", output)
    assert invalid.returncode != 0 and "Surface-distance increment shorter" in invalid.stderr
    # Roundoff in independently tabulated coordinates is tolerated; this
    # allowance does not establish that the surface coordinate is accurate.
    bad_edge.write_text("x,s,u\n0,0,1\n.5,.49999,1\n1,.99998,1\n")
    rounded = run(bad_edge, "2000000", output)
    assert rounded.returncode == 0, rounded.stderr
    naca = root / "cases/naca2412/upper_edge.csv"
    eqh = run(root / "cases/eqh1260/edge_velocity.csv", "3200000", output, "--bubble-restart")
    assert eqh.returncode == 0 and "warning=negative_laminar_skin_friction_before_model_separation" in eqh.stderr
    combined = run(naca, "2200000", output, ".05", "--bubble-restart")
    assert combined.returncode == 0 and "trip_status=downstream_of_assumed_turbulent_restart" in combined.stderr
    assert "laminar_separation_attached_H12_limit=3.55" in combined.stderr
    with output.open() as stream:
        separation = list(csv.DictReader(stream))[-1]
    with Path(str(output) + ".turbulent.csv").open() as stream:
        restarted = list(csv.DictReader(stream))[0]
    u, theta, s = (float(separation[k]) for k in ("ue_over_uinf", "theta_over_c", "s_over_c"))
    expected_restart = s + 700*(2200000*u*theta)**.7/(2200000*u)
    assert abs(float(restarted["s_over_c"])-expected_restart) < 2e-12
    assert abs(float(restarted["theta_over_c"])-theta) < 2e-12
    inside = run(naca, "2200000", output, ".014", "--bubble-restart")
    assert inside.returncode != 0 and "Trip inside separated bubble" in inside.stderr

    # Zero-shear mode is an explicitly requested Green/Head extrapolation.
    zero = os.environ.copy()
    zero["PIPEFLOW_TURBULENT_STOP"] = "green_zero_shear"
    wrong_friction = run(root / "cases/eqh1260/edge_velocity.csv", "3200000", output, "--bubble-restart", env=zero)
    assert wrong_friction.returncode != 0 and "requires PIPEFLOW_TURBULENT_FRICTION=green" in wrong_friction.stderr
    zero["PIPEFLOW_TURBULENT_FRICTION"] = "green"
    zero["PIPEFLOW_SEPARATION_H12"] = "2"
    conflicting = run(root / "cases/eqh1260/edge_velocity.csv", "3200000", output, "--bubble-restart", env=zero)
    assert conflicting.returncode != 0 and "unused with green_zero_shear" in conflicting.stderr
    del zero["PIPEFLOW_SEPARATION_H12"]
    zero_run = run(root / "cases/eqh1260/edge_velocity.csv", "3200000", output, "--bubble-restart", env=zero)
    assert zero_run.returncode == 0 and "turbulent_status=green_model_zero_shear" in zero_run.stderr, zero_run.stderr
    assert "warning=green_zero_shear_exploratory" in zero_run.stderr and "separation_H12=disabled" in zero_run.stderr
    with Path(str(output)+'.turbulent.csv').open() as stream:
        zero_rows = list(csv.DictReader(stream))
    assert all(float(r['cf_local']) > 0 for r in zero_rows[:-1]) and float(zero_rows[-1]['cf_local']) == 0
    assert abs(float(zero_rows[-1]['x_over_c'])-0.9906570561)<1e-8

    pohl = os.environ.copy()
    pohl["PIPEFLOW_LAMINAR_MODEL"] = "pohlhausen"
    eqh = root / "cases/eqh1260/edge_velocity.csv"
    quartic_separation = run(eqh, "3200000", output, "--bubble-restart", env=pohl)
    assert quartic_separation.returncode == 0 and "laminar_separation_attached_H12_limit=3.5" in quartic_separation.stderr
    ambiguous = run(eqh, "3200000", output, ".7628", "--bubble-restart")
    assert ambiguous.returncode != 0 and "refine PIPEFLOW_MAX_STEP" in ambiguous.stderr
    refined = os.environ.copy()
    refined["PIPEFLOW_MAX_STEP"] = ".0001"
    resolved = run(eqh, "3200000", output, ".7628", "--bubble-restart", env=refined)
    assert resolved.returncode == 0 and "transition=forced_trip" in resolved.stderr
    # At this trip lambda is below -0.09 but the quartic profile remains
    # attached; using the Thwaites criterion here would reject the trip.
    trip = run(eqh, "3200000", output, ".78", env=pohl)
    assert trip.returncode == 0 and "transition=forced_trip" in trip.stderr
    with output.open() as stream:
        last = list(csv.DictReader(stream))[-1]
    assert float(last["lambda"]) < -.09 and float(last["lambda"]) > -.1567347
    assert "laminar_model=pohlhausen" in trip.stderr

    pohl["PIPEFLOW_LAMINAR_MODEL"] = "unknown"
    invalid = run(edge, "2000000", output, env=pohl)
    assert invalid.returncode != 0 and "PIPEFLOW_LAMINAR_MODEL" in invalid.stderr

    for model, coefficient in (("thwaites", .45), ("pohlhausen", 4*37/315)):
        initial = os.environ.copy()
        initial["PIPEFLOW_LAMINAR_MODEL"] = model
        initial["PIPEFLOW_INITIAL_THETA_OVER_C"] = ".001"
        seeded = run(edge, "10000", output, env=initial)
        assert seeded.returncode == 0 and "initial_theta_source=user" in seeded.stderr
        with output.open() as stream:
            seeded_rows = list(csv.DictReader(stream))
        assert float(seeded_rows[0]["x_over_c"]) == 0
        assert float(seeded_rows[0]["theta_over_c"]) == .001
        theta = float(seeded_rows[-1]["theta_over_c"])
        expected = (.001**2 + coefficient/10000)**.5
        assert abs(theta/expected-1) < 1e-7, (model, theta, expected)
        # A forced transition at a seeded first station must hand off the
        # supplied state exactly, not reject the trip as upstream.
        seeded_trip = run(edge, "10000", output, "0", env=initial)
        assert seeded_trip.returncode == 0 and "transition=forced_trip x_over_c=0" in seeded_trip.stderr, seeded_trip.stderr
        with output.open() as stream:
            first = list(csv.DictReader(stream))
        with Path(str(output)+'.turbulent.csv').open() as stream:
            turbulent = list(csv.DictReader(stream))
        assert len(first) == 1 and float(first[0]['theta_over_c']) == .001
        assert float(turbulent[0]['x_over_c']) == 0 and float(turbulent[0]['theta_over_c']) == .001
        shifted = temp/'shifted_seeded.csv'
        shifted.write_text('x,s,u\n.1,0,1\n.5,.4,1\n1,.9,1\n')
        shifted_trip = run(shifted, '10000', output, '.1', env=initial)
        assert shifted_trip.returncode == 0 and 'transition=forced_trip x_over_c=0.1' in shifted_trip.stderr, shifted_trip.stderr
        with Path(str(output)+'.turbulent.csv').open() as stream:
            first_turbulent = next(csv.DictReader(stream))
        assert float(first_turbulent['x_over_c']) == .1 and float(first_turbulent['theta_over_c']) == .001
        initial["PIPEFLOW_INITIAL_THETA_OVER_C"] = "-1"
        invalid = run(edge, "10000", output, env=initial)
        assert invalid.returncode != 0 and "PIPEFLOW_INITIAL_THETA_OVER_C" in invalid.stderr
        initial["PIPEFLOW_INITIAL_THETA_OVER_C"] = ".001"
        stagnation = temp / "stagnation.csv"
        stagnation.write_text("x,s,u\n0,0,0\n.5,.5,.5\n1,1,1\n")
        invalid = run(stagnation, "10000", output, env=initial)
        assert invalid.returncode != 0 and "positive initial edge velocity" in invalid.stderr
        adverse = temp / "initial_adverse.csv"
        adverse.write_text("x,s,u\n0,0,1\n.05,.05,.995\n.1,.1,.99\n")
        initial["PIPEFLOW_INITIAL_THETA_OVER_C"] = ".02"
        invalid = run(adverse, "10000", output, env=initial)
        assert invalid.returncode != 0 and "Initial " in invalid.stderr and "separated" in invalid.stderr
        # lambda=-0.12 is separated under Thwaites but attached under the
        # Pohlhausen criterion; the startup guard must use the selected model.
        initial["PIPEFLOW_INITIAL_THETA_OVER_C"] = str((.12/1000)**.5)
        intermediate = run(adverse, "10000", output, env=initial)
        if model == "thwaites":
            assert intermediate.returncode != 0 and "separated" in intermediate.stderr
        else:
            assert intermediate.returncode == 0, intermediate.stderr

    offset_edge = temp / "offset.csv"
    offset_edge.write_text("x,s,u\n0,.1,1\n.5,.5,1\n1,1,1\n")
    invalid = run(offset_edge, "2000000", output)
    assert invalid.returncode != 0 and "Surface distance must start at zero" in invalid.stderr
print("PASS: natural/forced ordering, handoff, stale output and input guards")

# A near-trailing-edge profile is incomplete unless it reaches x/c=1 within
# the documented 1e-6 coordinate tolerance. Validate all rows, not only the
# final one; otherwise malformed input can silently produce a plausible drag.
with tempfile.TemporaryDirectory() as directory:
    profile = Path(directory) / "wake.csv"
    wake = BUILD / "wake_drag"
    def run_wake(*options):
        return subprocess.run([wake, profile, profile, *options], capture_output=True, text=True)
    profile.write_text("x,s,u,theta,h\n.5,.5,1,.001,1.4\n1,1,1,.002,1.4\n")
    valid = run_wake()
    assert valid.returncode == 0 and "trailing_edge_SY_estimate=" in valid.stdout
    profile.write_text("x,s,u,theta,h\n.5,.5,1,.001,1.4\n.9995,.9995,1,.002,1.4\n")
    assert run_wake().returncode != 0
    incomplete = run_wake("--allow-incomplete")
    assert incomplete.returncode == 0 and "incomplete_SY_proxy=" in incomplete.stdout
    for bad in (".5,.5,1,.001,1.4\n1,.5,1,.002,1.4\n",
                ".5,.5,-1,.001,1.4\n1,1,1,.002,1.4\n",
                ".5,.5,1,.001,1.4\n1.1,1,1,.002,1.4\n"):
        profile.write_text("x,s,u,theta,h\n" + bad)
        assert run_wake("--allow-incomplete").returncode != 0, bad
print("PASS: wake endpoint labeling and profile input guards")
