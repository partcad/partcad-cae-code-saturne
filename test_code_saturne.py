#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""What can be checked about this package, with and without code_saturne in the room.

Without it: the EnSight Gold readers, the owner of each boundary face, the mass
flow read from the log, the convergence test, the measurements and which
findings name a limit, a whole run over the files code_saturne leaves behind --
written here in its formats -- and that a machine with no code_saturne -- or a
part code_saturne cannot pose -- is told so. With it, in this package's image,
the example pipe is solved and compared with Hagen-Poiseuille.

Run with `pytest` from this directory, beside an installed `partcad` (for the
sandbox helpers the script imports; see `conftest.py`).
"""

import math
import os

import pytest

support = pytest.importorskip("cae_support", reason="needs a partcad with wrappers/cae_support.py")

import cfd_code_saturne  # noqa: E402
import saturne_common as saturne  # noqa: E402

# Two tetrahedra sharing the face (1, 2, 3), and the boundary as its own part
# with its own numbering, the way code_saturne writes them.
GEOMETRY = """results
Output by code_saturne version 9.0.2
node id assign
element id assign
part
         1
Fluid domain
coordinates
         5
0
1
0
0
1
0
0
1
0
1
0
0
0
1
1
tetra4
         2
         1         2         3         4
         2         3         4         5
part
         2
Boundary
coordinates
         3
0
1
0
0
0
1
0
0
0
tria3
         1
         1         2         3
"""


def test_the_geometry_and_a_variable_are_read_part_by_part(tmp_path):
    (tmp_path / "results.geo").write_text(GEOMETRY)
    (tmp_path / "results.velocity.00001").write_text("Velocity\npart\n         1\ntetra4\n1\n2\n0\n0\n0\n0\n")
    parts = saturne.read_geometry(str(tmp_path / "results.geo"))
    assert parts[1][0] == "Fluid domain" and len(parts[1][1]) == 5
    assert parts[1][2]["tetra4"] == [[0, 1, 2, 3], [1, 2, 3, 4]]
    assert parts[2][2]["tria3"] == [[0, 1, 2]]
    velocity = saturne.read_variable(str(tmp_path / "results.velocity.00001"), 3)
    assert velocity[1]["tetra4"] == [(1.0, 0.0, 0.0), (2.0, 0.0, 0.0)]


def test_each_boundary_face_finds_the_cell_that_owns_it(tmp_path):
    (tmp_path / "results.geo").write_text(GEOMETRY)
    parts = saturne.read_geometry(str(tmp_path / "results.geo"))
    fluid, boundary, owners = saturne.boundary_cells(parts)
    assert (fluid, boundary) == (1, 2)
    # The boundary face is (0,0,0), (1,0,0), (0,1,0): a face of the first cell.
    assert owners["tria3"] == [("tetra4", 0)]


def test_the_outflow_is_the_last_balance_code_saturne_printed():
    table = """
   ** BOUNDARY MASS FLOW INFORMATION
Boundary type          Code    Nb faces           Mass flow
Smooth wall               5       11602         0.000000000e+00
Free outlet               3         316         %s
Free inlet               14         316        -1.0e-03
"""
    log = table % "9.0e-04" + table % "1.414646058e-03"
    assert cfd_code_saturne._outflow(log) == pytest.approx(1.414646058e-3)
    with pytest.raises(support.ToolFailed):
        cfd_code_saturne._outflow("nothing printed")


def test_settled_means_the_residuals_fell_far_enough():
    assert cfd_code_saturne._settled([" iteration, velocity, pressure", "1, 8000, 7800", "500, 0.3, 0.06"], 1e-3)
    assert not cfd_code_saturne._settled([" iteration, velocity, pressure", "1, 8000, 7800", "300, 377, 70"], 1e-3)


def test_physical_groups_are_read_by_number(tmp_path):
    msh = tmp_path / "part.msh"
    msh.write_text(
        '$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n2\n2 1 "inlet0"\n2 2 "walls"\n$EndPhysicalNames\n'
    )
    assert saturne.physical_groups(str(msh)) == {"inlet0": 1, "walls": 2}


def test_a_machine_with_no_code_saturne_is_told_what_to_do(monkeypatch):
    monkeypatch.delenv(saturne.LAUNCHER_ENV, raising=False)
    monkeypatch.setattr(saturne.shutil, "which", lambda _name: None)
    monkeypatch.setattr(saturne, "DIRECTORIES", ())
    with pytest.raises(support.ToolMissing) as raised:
        saturne.find_launcher()
    message = str(raised.value)
    assert "dockerImage:" in message and saturne.LAUNCHER_ENV in message


def test_inlets_driven_differently_are_refused_rather_than_solved_wrong():
    request = {
        "boundary": [
            {"load": 1.0, "area": 1.0, "faces": [{"index": 0}]},
            {"load": 2.0, "area": 1.0, "faces": [{"index": 1}]},
            {"outlet": True, "area": 1.0, "faces": [{"index": 2}]},
        ]
    }
    result = cfd_code_saturne.process("/nonexistent.glb", request)
    assert result["success"] is False and "one reservoir" in result["exception"]


# --------------------------------------------------------------------------- #
# What a part's 'validation:' reads                                           #
# --------------------------------------------------------------------------- #

# The example pipe's bore, 10 mm across: its outlet's area in m^2, and in the
# mm^2 PartCAD states a port's area in.
BORE = math.pi * 0.005**2
BORE_MM2 = math.pi * 5.0**2


def test_the_measurements_are_partcads_names_in_si():
    """SI throughout, so nothing is converted; the Reynolds number by the formula Elmer and MOOSE use."""
    measured = cfd_code_saturne._measurements(1.5718e-6, [0.0201, 0.0399, 0.0], BORE, 900.0, 0.1)
    assert measured == {
        "flow_rate": pytest.approx(1.5718e-6),
        "peak_speed": pytest.approx(0.0399),
        "mean_speed": pytest.approx(1.5718e-6 / BORE),
        # A round outlet of that area is 10 mm across.
        "reynolds": pytest.approx(900.0 * (1.5718e-6 / BORE) * 0.01 / 0.1),
    }


def test_the_measurements_are_plain_floats():
    """What PartCAD hands a validation, and writes out as JSON: not a numpy scalar, which is a float's subclass."""
    numpy = pytest.importorskip("numpy")
    measured = cfd_code_saturne._measurements(
        numpy.float64(1.5718e-6), [numpy.float64(0.0399)], numpy.float64(BORE), numpy.float64(900.0), 0.1
    )
    assert sorted(measured) == ["flow_rate", "mean_speed", "peak_speed", "reynolds"]
    assert all(type(value) is float for value in measured.values())


def test_what_cannot_be_worked_out_is_left_out_rather_than_said_as_nought():
    """No cells, no peak; no outlet area, no mean speed nor Reynolds number -- and the drive is never the drop."""
    assert cfd_code_saturne._measurements(1e-6, [], 0.0, 900.0, 0.1) == {"flow_rate": 1e-6}
    assert "pressure_drop" not in cfd_code_saturne._measurements(1e-6, [0.1], BORE, 900.0, 0.1)


def test_every_finding_of_a_threshold_names_it():
    """What lets a part's own 'validation:' replace it: PartCAD does not fail a validated part over a 'limit'."""
    measured = {"flow_rate": 1e-7, "peak_speed": 80.0, "mean_speed": 1.0, "reynolds": 100.0}
    findings = cfd_code_saturne._verdict(measured, True, 500, {"max_velocity": 50, "min_flow_rate": 1e-6})
    assert [finding["limit"] for finding in findings] == ["max_velocity", "min_flow_rate"]
    assert cfd_code_saturne._verdict(measured, True, 500, {"max_velocity": 100, "min_flow_rate": 1e-8}) == []


def test_an_answer_that_cannot_be_trusted_names_no_limit():
    """A flow that did not settle, one too fast to be laminar, a port on nothing: no validation excuses them."""
    measured = {"flow_rate": 1e-3, "peak_speed": 3.0, "mean_speed": 2.0, "reynolds": 5000.0}
    findings = cfd_code_saturne._verdict(measured, False, 500, {"max_velocity": 50})
    assert len(findings) == 2
    assert "did not settle" in findings[0]["message"] and "turbulent" in findings[1]["message"]
    findings.append(saturne.nothing_covered({"port": "inlet"}))
    assert not any("limit" in finding for finding in findings)


# What a run leaves in 'RESU/<run>/' for the two tetrahedra of GEOMETRY, in the
# formats the script reads. The log's mass flow balance is the example pipe's,
# printed twice as code_saturne prints it along the way, the last one being the
# answer; the fields are EnSight Gold, a value per cell with every x before every
# y and every z, and the velocity is the pipe's mean and centreline speeds.
SOLVER_LOG = """
   ** BOUNDARY MASS FLOW INFORMATION
Boundary type          Code    Nb faces           Mass flow
Smooth wall               5       11602         0.000000000e+00
Free outlet               3         316         9.000000000e-04
Free inlet               14         316        -1.000000000e-03

   ** BOUNDARY MASS FLOW INFORMATION
Boundary type          Code    Nb faces           Mass flow
Smooth wall               5       11602         0.000000000e+00
Free outlet               3         316         1.414646058e-03
Free inlet               14         316        -1.414646058e-03
"""
SETTLED = " iteration, velocity, pressure\n1, 8000, 7800\n500, 0.3, 0.06\n"
UNSETTLED = " iteration, velocity, pressure\n1, 8000, 7800\n500, 377, 70\n"
VELOCITY = "Velocity\npart\n         1\ntetra4\n0\n0\n0\n0\n0.0201\n0.0399\n"
PRESSURE = "Pressure\npart\n         1\ntetra4\n63.2\n0.4\n"


def _code_saturne(monkeypatch, residuals=SETTLED):
    """code_saturne as far as the script can tell: a study made, a setup taken, and a run's files left behind.

    The mesher stands in too, writing the groups the zones are read from and
    owning to two elements.
    """
    monkeypatch.delenv("PARTCAD_CODE_SATURNE_STUDY", raising=False)
    monkeypatch.setattr(saturne, "find_launcher", lambda: "code_saturne")
    monkeypatch.setattr(saturne, "build_setup", lambda launcher, setup, description: None)

    def run(work, launcher, *arguments, log):
        if arguments[0] == "create":
            os.makedirs(os.path.join(work, "study", "case", "DATA"))
            os.makedirs(os.path.join(work, "study", "MESH"))
            return ""
        results = os.path.join(os.path.dirname(work), "RESU", "20261211-1200")
        os.makedirs(os.path.join(results, "postprocessing"))
        for name, text in (
            ("run_solver.log", SOLVER_LOG),
            ("residuals.csv", residuals),
            ("postprocessing/results.geo", GEOMETRY),
            ("postprocessing/results.velocity.00001", VELOCITY),
            ("postprocessing/results.pressure.00001", PRESSURE),
        ):
            with open(os.path.join(results, name), "w") as f:
                f.write(text)
        return ""

    def mesh(request, groups, size=0.05, order=1, rest=None, files=()):
        with open(files[0], "w") as f:
            f.write(
                "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n3\n"
                '2 1 "inlet0"\n2 2 "outlet0"\n2 3 "walls"\n$EndPhysicalNames\n'
            )
        return support.Mesh([], [], [(4, [1, 2], [])], {}, 0.1, [])

    monkeypatch.setattr(saturne, "run", run)
    monkeypatch.setattr(support, "mesh", mesh)


def _pipe(**parameters):
    """The example pipe's request: 5 mN on its 10 mm bore, a light oil."""
    return {
        "analysis": "cfd",
        "density": 900.0,
        "viscosity": 0.1,
        "boundary": [
            {"port": "inlet", "load": 0.005, "area": BORE_MM2, "faces": [{"index": 0}]},
            {"port": "outlet", "outlet": True, "area": BORE_MM2, "faces": [{"index": 1}]},
        ],
        **parameters,
    }


def test_a_run_answers_with_what_it_measured_and_notes_its_summary(monkeypatch, tmp_path):
    _code_saturne(monkeypatch)
    result = cfd_code_saturne.process(str(tmp_path / "pipe.glb"), _pipe())
    assert result["success"], result.get("exception")
    assert result["findings"] == []
    measured = result["measurements"]
    assert sorted(measured) == ["flow_rate", "mean_speed", "peak_speed", "reynolds"]
    # The last balance's outflow, over the density; the fastest cell.
    assert measured["flow_rate"] == pytest.approx(1.414646058e-3 / 900.0)
    assert measured["mean_speed"] == pytest.approx(measured["flow_rate"] / BORE)
    assert measured["peak_speed"] == pytest.approx(0.0399)
    assert measured["reynolds"] == pytest.approx(900.0 * measured["mean_speed"] * 0.01 / 0.1)
    # A run that went fine is a note, which PartCAD logs as INFO, and not a warning.
    assert not result.get("warnings")
    [note] = result["notes"]
    assert note.startswith("Flow rate %.4g m^3/s" % measured["flow_rate"])
    assert "peak speed %.4g m/s" % measured["peak_speed"] in note
    assert note.endswith("driven by 63.66 Pa, over 2 elements")
    assert (tmp_path / "pipe.glb").stat().st_size > 0


def test_a_run_past_its_thresholds_still_says_what_it_measured(monkeypatch, tmp_path):
    """A part's 'validation:' may have replaced the thresholds, so it is handed the numbers all the same."""
    _code_saturne(monkeypatch, residuals=UNSETTLED)
    result = cfd_code_saturne.process(str(tmp_path / "pipe.glb"), _pipe(max_velocity=0.01, min_flow_rate=1e-5))
    assert result["success"], result.get("exception")
    assert [finding.get("limit") for finding in result["findings"]] == [None, "max_velocity", "min_flow_rate"]
    assert "did not settle" in result["findings"][0]["message"]
    assert sorted(result["measurements"]) == ["flow_rate", "mean_speed", "peak_speed", "reynolds"]


def _here():
    try:
        saturne.find_launcher()
        return True
    except support.ToolMissing:
        return False


@pytest.mark.skipif(not _here(), reason="needs code_saturne")
def test_the_example_pipe_reads_hagen_poiseuille(tmp_path):
    build123d = pytest.importorskip("build123d")
    pytest.importorskip("gmsh")

    def disc(z):
        plane = build123d.Plane(origin=(0, 0, z), z_dir=(0, 0, 1))
        return [(plane * build123d.make_face(build123d.Circle(5))).wrapped]

    request = {
        "analysis": "cfd",
        "wrapped": build123d.Cylinder(5, 100).wrapped,
        "boundary": [
            {"port": "inlet", "location": [[0, 0, -50], [0, 0, 1], 0], "sketch": disc(-50), "load": 0.005},
            {"port": "outlet", "location": [[0, 0, 50], [0, 0, 1], 0], "sketch": disc(50), "outlet": True},
        ],
        "density": 900,
        "viscosity": 0.1,
        "mesh_size": 0.008,
    }
    assert support.prepare(request) == []
    result = cfd_code_saturne.process(str(tmp_path / "pipe.glb"), request)
    assert result["success"], result.get("exception")
    measured = result["measurements"]
    expected = 0.005 / (8 * math.pi * 0.1 * 0.1) * math.pi * 0.005**2
    assert measured["flow_rate"] == pytest.approx(expected, rel=0.02)
    assert measured["mean_speed"] == pytest.approx(measured["flow_rate"] / BORE, rel=1e-3)
    # Hagen-Poiseuille's centreline is twice its mean speed.
    assert measured["peak_speed"] == pytest.approx(2.0 * measured["mean_speed"], rel=0.03)
    assert measured["reynolds"] == pytest.approx(900 * measured["mean_speed"] * 0.01 / 0.1, rel=1e-3)
    assert "pressure_drop" not in measured
    assert not result.get("warnings") and "Flow rate" in result["notes"][0]
