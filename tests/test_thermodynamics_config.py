"""Tests for thermodynamic parameters configuration."""

import unittest
import json
from pathlib import Path
from dna_commons.thermodynamics import ThermodynamicParams


class TestThermodynamicParamsConfig(unittest.TestCase):
    """Tests for ThermodynamicParams configuration loading."""

    def test_from_dict(self):
        """Test creating params from dictionary."""
        config = {
            'mv_conc': 100.0,
            'dv_conc': 2.0,
            'dntp_conc': 0.3,
            'dna_conc': 75.0,
            'temp_c': 25.0
        }
        params = ThermodynamicParams.from_dict(config)

        self.assertEqual(params.mv_conc, 100.0)
        self.assertEqual(params.dv_conc, 2.0)
        self.assertEqual(params.dntp_conc, 0.3)
        self.assertEqual(params.dna_conc, 75.0)
        self.assertEqual(params.temp_c, 25.0)

    def test_from_dict_partial(self):
        """Test from_dict with only some parameters."""
        config = {
            'mv_conc': 100.0,
            'dv_conc': 2.0,
            'dntp_conc': 0.3,
            'dna_conc': 75.0,
            'temp_c': 25.0
        }
        params = ThermodynamicParams.from_dict(config)
        self.assertIsInstance(params, ThermodynamicParams)

    def test_from_dict_ignores_invalid_fields(self):
        """Test that from_dict ignores invalid field names."""
        config = {
            'mv_conc': 100.0,
            'invalid_field': 999.0,  # Should be ignored
            'dv_conc': 2.0,
            'dntp_conc': 0.3,
            'dna_conc': 75.0,
            'temp_c': 25.0
        }
        params = ThermodynamicParams.from_dict(config)
        self.assertEqual(params.mv_conc, 100.0)
        self.assertFalse(hasattr(params, 'invalid_field'))

    def test_load_default_library_config(self):
        """Test loading from library default config."""
        # Make sure user config doesn't exist
        user_config_path = Path.home() / '.dna_commons' / 'thermodynamic_params.json'

        if user_config_path.exists():
            # Temporarily rename it
            backup_path = user_config_path.with_suffix('.json.test_backup')
            user_config_path.rename(backup_path)

        try:
            params = ThermodynamicParams.load_default()

            # Should have loaded library defaults
            self.assertEqual(params.mv_conc, 50.0)
            self.assertEqual(params.dv_conc, 4.0)
            self.assertEqual(params.dntp_conc, 0.5)
            self.assertEqual(params.dna_conc, 50.0)
            self.assertEqual(params.temp_c, 37.0)

        finally:
            # Restore if we backed it up
            if user_config_path.with_suffix('.json.test_backup').exists():
                user_config_path.with_suffix('.json.test_backup').rename(user_config_path)

    def test_load_default_with_user_override(self):
        """Test that user config overrides library defaults."""
        # Create user config in actual location
        user_config_dir = Path.home() / '.dna_commons'
        user_config_path = user_config_dir / 'thermodynamic_params.json'

        # Backup existing config if it exists
        backup_path = None
        if user_config_path.exists():
            backup_path = user_config_path.with_suffix('.json.backup')
            user_config_path.rename(backup_path)

        try:
            # Create test config
            user_config_dir.mkdir(exist_ok=True)
            user_config = {
                'mv_conc': 75.0,
                'dv_conc': 3.0
            }

            with open(user_config_path, 'w') as f:
                json.dump(user_config, f)

            params = ThermodynamicParams.load_default()

            # User overrides should be applied
            self.assertEqual(params.mv_conc, 75.0)
            self.assertEqual(params.dv_conc, 3.0)

            # Non-overridden values should use library defaults
            self.assertEqual(params.dntp_conc, 0.5)
            self.assertEqual(params.dna_conc, 50.0)
            self.assertEqual(params.temp_c, 37.0)

        finally:
            # Cleanup: remove test config
            if user_config_path.exists():
                user_config_path.unlink()

            # Restore backup if it existed
            if backup_path and backup_path.exists():
                backup_path.rename(user_config_path)

    def test_load_default_with_invalid_user_config(self):
        """Test that invalid user config falls back to library defaults."""
        user_config_dir = Path.home() / '.dna_commons'
        user_config_path = user_config_dir / 'thermodynamic_params.json'

        # Backup existing config if it exists
        backup_path = None
        if user_config_path.exists():
            backup_path = user_config_path.with_suffix('.json.backup')
            user_config_path.rename(backup_path)

        try:
            # Create invalid JSON config
            user_config_dir.mkdir(exist_ok=True)
            with open(user_config_path, 'w') as f:
                f.write("{ invalid json }")

            # Should fall back to library defaults without crashing
            params = ThermodynamicParams.load_default()

            self.assertEqual(params.mv_conc, 50.0)
            self.assertEqual(params.dv_conc, 4.0)

        finally:
            # Cleanup
            if user_config_path.exists():
                user_config_path.unlink()

            # Restore backup if it existed
            if backup_path and backup_path.exists():
                backup_path.rename(user_config_path)

    def test_to_primer3_dict(self):
        """Test conversion to primer3 parameter dictionary."""
        params = ThermodynamicParams(
            mv_conc=100.0,
            dv_conc=2.0,
            dntp_conc=0.3,
            dna_conc=75.0,
            temp_c=25.0
        )

        primer3_dict = params.to_primer3_dict()

        # Should include all except temp_c
        self.assertEqual(primer3_dict['mv_conc'], 100.0)
        self.assertEqual(primer3_dict['dv_conc'], 2.0)
        self.assertEqual(primer3_dict['dntp_conc'], 0.3)
        self.assertEqual(primer3_dict['dna_conc'], 75.0)
        self.assertNotIn('temp_c', primer3_dict)


if __name__ == '__main__':
    unittest.main()
