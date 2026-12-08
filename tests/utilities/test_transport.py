import pytest
import numpy as np


def test_transport_db_loads_and_has_docs():
    from rxn_ca.utilities.transport import TransportDatabase

    db = TransportDatabase.from_chemsys("Ba-Ti-O")
    assert len(db.docs) > 0


def test_transport_db_nearest_temperature_lookup():
    from rxn_ca.utilities.transport import TransportDatabase

    db = TransportDatabase.from_chemsys("Ba-Ti-O")

    # BaTiO3 is present at 1000.0K in the data; 1001 should choose nearest (1000)
    doc_exact = db.get_doc("BaTiO3", 1000.0)
    doc_near = db.get_doc("BaTiO3", 1001.0)
    assert doc_exact.reduced_formula == "BaTiO3"
    assert doc_near.reduced_formula == "BaTiO3"
    assert float(doc_near.temperature) == float(doc_exact.temperature)


def test_transport_doc_from_py_oats_serialized_dict_minimal_fields():
    from rxn_ca.utilities.transport import TransportDoc

    d = {
        "reduced_formula": "BaTiO3",
        "temperature": 1000.0,
        "species": ["Ba", "Ti", "O"],
        "mapping": {"Ba": 0, "Ti": 1, "O": 2},
        "L_tensor": {
            "@module": "numpy",
            "@class": "array",
            "dtype": "float64",
            "data": [[1.0, 2.0, 3.0], [2.0, 4.0, 5.0], [3.0, 5.0, 6.0]],
        },
        "L_tensor_self": {
            "@module": "numpy",
            "@class": "array",
            "dtype": "float64",
            "data": [[1.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 6.0]],
        },
        # extra fields from py-oats that rxn_ca doesn't need should be ignored
        "times": [0.0, 1.0],
        "correlation_functions": {"Ba-Ba": {"total": [0.0, 1.0]}},
    }

    doc = TransportDoc.from_py_oats_dict(d)
    assert doc.reduced_formula == "BaTiO3"
    assert doc.temperature == 1000.0
    assert doc.species == ["Ba", "Ti", "O"]
    assert doc.mapping["Ti"] == 1
    assert isinstance(doc.L_tensor, np.ndarray)
    assert isinstance(doc.L_tensor_self, np.ndarray)
    assert doc.L_tensor_dis is not None
    np.testing.assert_allclose(doc.L_tensor_dis, doc.L_tensor - doc.L_tensor_self)


def test_compute_fluxes_returns_species_dict():
    from rxn_ca.utilities.transport import TransportDatabase

    db = TransportDatabase.from_chemsys("Ba-Ti-O")
    mu = {"Ba": 0.1, "Ti": -0.05, "O": 0.02}
    fluxes = db.compute_fluxes("BaTiO3", 1000.0, mu)
    assert isinstance(fluxes, dict)
    assert set(fluxes.keys()) == {"Ba", "Ti", "O"}


def test_compute_fluxes_identity_fallback_for_unknown_formula():
    from rxn_ca.utilities.transport import TransportDatabase

    db = TransportDatabase.from_chemsys("Ba-Ti-O")
    mu = {"Ba": 0.1, "Ti": -0.05, "O": 0.02}
    # Unknown formula should return identity-scaled flux without raising
    fluxes = db.compute_fluxes("XYZ", 1000.0, mu)
    assert isinstance(fluxes, dict)
    assert set(fluxes.keys()) == {"Ba", "Ti", "O"}


# Arrhenius interpolation of the self tensor. Synthetic BaO docs whose diagonal self terms follow
# L_ii = A_i exp(-Ea_i / kT) exactly, so the fit must reproduce them at any temperature.

_KB = 8.617333262e-5
_A = np.array([2.0e3, 5.0e2])
_EA = np.array([0.8, 1.2])


def _arrhenius_diag(T):
    return _A * np.exp(-_EA / (_KB * T))


def _bao_doc(T, diag=None):
    from rxn_ca.utilities.transport import TransportDoc

    diag = _arrhenius_diag(T) if diag is None else np.asarray(diag, float)
    full = np.array([[diag[0] * 1.5, 0.1], [0.1, diag[1] * 1.5]])
    return TransportDoc(reduced_formula="BaO", temperature=T, species=["Ba", "O"], mapping={"Ba": 0, "O": 1},
                        L_tensor=full, L_tensor_self=np.diag(diag))


def _bao_db(interpolation, temps=(1000.0, 1200.0, 1400.0)):
    from rxn_ca.utilities.transport import TransportDatabase

    db = TransportDatabase(interpolation=interpolation)
    db.ingest([_bao_doc(T) for T in temps])
    return db


def test_arrhenius_interpolates_and_extrapolates_the_self_tensor():
    db = _bao_db("arrhenius")
    for T in (1100.0, 1350.0, 800.0, 1600.0):  # between, and outside, the computed temperatures
        np.testing.assert_allclose(np.diag(db.get_doc("BaO", T).L_tensor_self), _arrhenius_diag(T), rtol=1e-9)
    a, b = db.arrhenius_fit("BaO")[0]
    assert b == pytest.approx(-_EA[0] / _KB, rel=1e-9)  # slope is -Ea / k_B


def test_nearest_holds_the_nearest_computed_value():
    db = _bao_db("nearest")
    np.testing.assert_allclose(np.diag(db.get_doc("BaO", 1090.0).L_tensor_self), _arrhenius_diag(1000.0))
    np.testing.assert_allclose(np.diag(db.get_doc("BaO", 800.0).L_tensor_self), _arrhenius_diag(1000.0))


def test_arrhenius_leaves_the_full_tensor_and_the_stored_docs_alone():
    db = _bao_db("arrhenius")
    nearest = db.get_doc("BaO", 1000.0)
    doc = db.get_doc("BaO", 1090.0)
    np.testing.assert_array_equal(doc.L_tensor, _bao_doc(1000.0).L_tensor)
    np.testing.assert_allclose(np.diag(nearest.L_tensor_self), _arrhenius_diag(1000.0), rtol=1e-9)
    # the stored doc is not modified by the lookup
    stored = [d for d in db.docs if d.temperature == 1000.0][0]
    np.testing.assert_array_equal(stored.L_tensor_self, np.diag(_arrhenius_diag(1000.0)))


def test_arrhenius_keeps_the_nearest_value_without_two_positive_points():
    from rxn_ca.utilities.transport import TransportDatabase

    db = TransportDatabase(interpolation="arrhenius")
    # O is non-positive at 1200 K, so it has one usable point: no fit, nearest value kept; Ba is fitted
    db.ingest([_bao_doc(1000.0), _bao_doc(1200.0, [_arrhenius_diag(1200.0)[0], -1.0])])
    assert set(db.arrhenius_fit("BaO")) == {0}
    doc = db.get_doc("BaO", 1050.0)
    assert doc.L_tensor_self[0, 0] == pytest.approx(_arrhenius_diag(1050.0)[0], rel=1e-9)
    assert doc.L_tensor_self[1, 1] == pytest.approx(_arrhenius_diag(1000.0)[1])


def test_ingest_resets_the_arrhenius_fits():
    db = _bao_db("arrhenius", temps=(1000.0, 1200.0))
    first = db.arrhenius_fit("BaO")
    db.ingest(_bao_doc(1400.0, _arrhenius_diag(1400.0) * 10))  # off the line: the fit must change
    assert db.arrhenius_fit("BaO") != first


def test_unknown_interpolation_raises():
    from rxn_ca.utilities.transport import TransportDatabase

    with pytest.raises(ValueError, match="interpolation"):
        TransportDatabase(interpolation="linear")


def test_from_chemsys_passes_the_interpolation():
    from rxn_ca.utilities.transport import TransportDatabase

    db = TransportDatabase.from_chemsys("Ba-Ti-O", interpolation="arrhenius")
    assert db.interpolation == "arrhenius"
