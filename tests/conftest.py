"""Never read or update a learner's dashboard profile during tests."""

import pytest


@pytest.fixture(autouse=True)
def isolated_dashboard_profile(monkeypatch, request):
    from organic_chemistry_toolkit import _dashboard_shell

    profile = _dashboard_shell._Profile

    def test_profile(path=None):
        if path is None:
            path = request.getfixturevalue("tmp_path") / ".octk" / "dashboard.json"
        return profile(path)

    monkeypatch.setattr(_dashboard_shell, "_Profile", test_profile)
