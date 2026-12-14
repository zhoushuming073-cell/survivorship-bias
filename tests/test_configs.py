"""Validate all YAML experiment configs and pre-registered protocol parameters."""

from __future__ import annotations

from pathlib import Path
import yaml


def test_all_yaml_configs_parse_and_have_valid_seeds():
    cfg_dir = Path("configs")
    expected = [
        "exp_smoke.yaml",
        "exp_main_v1.yaml",
        "exp_stress_v1.yaml",
        "exp_empirical_kf49.yaml",
        "exp_empirical_kf49_smoke.yaml",
    ]
    for fn in expected:
        p = cfg_dir / fn
        assert p.exists(), f"Missing config {p}"
        data = yaml.safe_load(p.read_text(encoding="utf-8"))
        assert isinstance(data, dict)
        assert "version" in data
        assert ("seed_main" in data) or ("seed" in data)
