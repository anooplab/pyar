"""Regression tests for stochastic encounter sampling."""
import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from pyar.sampling.sphere import fibonacci_sphere, randomized_fibonacci_sphere
from pyar.sampling.trial_generator import generate_points, generate_trial_vectors, create_trial_geometries


def test_fibonacci_randomization_preserves_pairwise_angles():
    base = fibonacci_sphere(32)
    a = randomized_fibonacci_sphere(32, seed=17)
    b = randomized_fibonacci_sphere(32, seed=18)
    np.testing.assert_allclose(a @ a.T, base @ base.T, atol=1e-12)
    np.testing.assert_allclose(b @ b.T, base @ base.T, atol=1e-12)
    np.testing.assert_allclose(np.linalg.norm(a, axis=1), 1.0, atol=1e-12)
    assert not np.allclose(a, b)


def test_independent_runs_change_both_sampling_spaces_even_with_same_offset():
    a = generate_points(32, sequence_offset=2)
    b = generate_points(32, sequence_offset=2)
    assert not np.allclose(a[:, :3], b[:, :3])
    ra = Rotation.from_euler("zxz", a[:, 3:]).as_matrix()
    rb = Rotation.from_euler("zxz", b[:, 3:]).as_matrix()
    assert not np.allclose(ra, rb)


def test_seed_and_offset_replay_and_atomic_monomer():
    a = generate_trial_vectors(20, seed=43, sequence_offset=3)
    b = generate_trial_vectors(20, seed=43, sequence_offset=3)
    c = generate_trial_vectors(20, seed=43, sequence_offset=4)
    np.testing.assert_array_equal(a, b)
    assert not np.allclose(a[:, :3], c[:, :3])
    assert not np.allclose(a[:, 3:], c[:, 3:])
    atom = generate_trial_vectors(20, seed=43, sequence_offset=3, use_angles=False)
    np.testing.assert_array_equal(a[:, :3], atom[:, :3])
    np.testing.assert_array_equal(atom[:, 3:], 0.0)


def test_explicit_legacy_sampling_stays_deterministic():
    options = dict(direction_method="fibonacci", rotation_method="halton", sequence_offset=2)
    np.testing.assert_array_equal(generate_trial_vectors(12, **options),
                                  generate_trial_vectors(12, **options))


def test_saved_batch_replay(tmp_path, monkeypatch):
    from types import SimpleNamespace
    import pyar.sampling.trial_generator as generation
    # Use a fake merger to test the actual sampling/serialization boundary
    # independently of the molecular-contact algorithm.
    seen = []
    def merge(vector, *args, **kwargs):
        seen.append(np.array(vector))
        return SimpleNamespace(mol_to_xyz=lambda path: None)
    monkeypatch.setattr(generation, "merge_two_molecules", merge)
    monomer = SimpleNamespace(number_of_atoms=2)
    create_trial_geometries("geom", None, monomer, 5, None, directory=tmp_path,
                            reuse_saved_vectors=True)
    first = np.array(seen)
    saved = (tmp_path / "trial_vectors.dat").read_bytes()
    seen.clear()
    create_trial_geometries("geom", None, monomer, 5, None, directory=tmp_path,
                            reuse_saved_vectors=True)
    np.testing.assert_array_equal(first, seen)
    assert (tmp_path / "trial_vectors.dat").read_bytes() == saved
    with pytest.raises(ValueError, match="Invalid saved trial vectors"):
        create_trial_geometries("geom", None, monomer, 6, None, directory=tmp_path,
                                reuse_saved_vectors=True)
