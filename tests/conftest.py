"""Conservative categories: existing composed tests are integration by default.

Scientific campaigns must opt in explicitly; benchmark-harness tests are not
scientific validation. All categories still execute in the full CI suite.
"""

import shutil

import pytest

UNIT_FILES = {
    "test_persistence.py",
    "test_formula_generator.py",
    "test_coordinate_graph.py",
    "test_selection_policy.py",
    "test_selection_distances.py",
    "test_solvation_request.py",
    "test_conformer_request.py",
    "test_aggregation_request.py",
    "test_release_evidence.py",
    "test_scientific_validation.py",
}
REGRESSION_FILES = {
    "test_reaction_review_regressions.py",
    "test_cli_review.py",
    "test_intramolecular_scan.py",
    "test_safe_recovery.py",
    "test_optimization_recovery_audit.py",
    "test_packaging_metadata.py",
    "test_installation_contract.py",
    "test_backend_failures.py",
}


def pytest_collection_modifyitems(items):
    # CI installs OpenBabel, so these run there; local runs without it skip
    # them with a clear reason instead of failing.
    skip_obabel = pytest.mark.skip(
        reason="requires the OpenBabel 'obabel' executable on PATH"
    )
    obabel_missing = shutil.which("obabel") is None
    for item in items:
        if obabel_missing and item.get_closest_marker("requires_obabel"):
            item.add_marker(skip_obabel)
        name = item.path.name
        if not any(
            item.get_closest_marker(m) for m in ("unit", "integration", "scientific")
        ):
            item.add_marker(
                pytest.mark.unit if name in UNIT_FILES else pytest.mark.integration
            )
        if name in REGRESSION_FILES:
            item.add_marker(pytest.mark.regression)


@pytest.fixture
def inline_directory_worker(monkeypatch, request):
    """Keep patched scientific engines in-process; never used by native tests."""
    if request.node.get_closest_marker("external_backend"):
        yield
        return
    from workspace_support import working_directory

    def execute(operation, *args, directory, **kwargs):
        with working_directory(directory):
            return operation(*args, **kwargs)

    monkeypatch.setattr("pyar.directory_execution.run_in_directory", execute)
    yield


@pytest.fixture
def deterministic_workflow_backend(monkeypatch):
    """Shared recording backend; successful fake results are not science evidence."""
    from workflow_golden_support import DeterministicBackend

    return DeterministicBackend(monkeypatch)
