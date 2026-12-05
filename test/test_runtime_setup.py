"""Installer entry point, R library isolation, and missing-package checks."""
import io
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import medicell


class RuntimeSetupTests(unittest.TestCase):
    def test_installer_usage(self):
        result = subprocess.run(['bash', str(ROOT / 'setup.sh'), '--help'],
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        self.assertEqual(result.returncode, 0, result.stdout)
        for option in ('--check-only', '--enigma-src', '--peer-src'):
            self.assertIn(option, result.stdout)
        self.assertIn('R4.4.3', result.stdout)
        self.assertIn('r3.6.3', result.stdout)

    def test_installer_check_only(self):
        # The probe must work with the actual supported bcftools/GT interface.
        result = subprocess.run(['bash', str(ROOT / 'setup.sh'), '--check-only'],
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        self.assertEqual(result.returncode, 0, result.stdout)

    def check_archive(self, link_target):
        with tempfile.TemporaryDirectory() as tmp:
            archive = Path(tmp) / 'source.tar.gz'
            with tarfile.open(archive, 'w:gz') as tf:
                readme = tarfile.TarInfo('package/README')
                readme.size = 4
                tf.addfile(readme, io.BytesIO(b'test'))
                link = tarfile.TarInfo('package/docs')
                link.type = tarfile.SYMTYPE
                link.linkname = link_target
                tf.addfile(link)
            return subprocess.run(['bash', str(ROOT / 'setup.sh'), '--skip-env-create',
                                   '--reinstall', '--enigma-src', str(archive)], text=True,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT)

    def test_source_archive_allows_safe_links(self):
        # PEER's upstream archive uses a relative symlink for External/Eigen.
        result = self.check_archive('README')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Invalid ENIGMA package source', result.stdout)

    def test_source_archive_rejects_escaping_links(self):
        result = self.check_archive('../../outside-source')
        self.assertNotEqual(result.returncode, 0)
        self.assertNotIn('Invalid ENIGMA package source', result.stdout)
        self.assertTrue('Unsafe source archive' in result.stdout or
                        'outside the destination' in result.stdout, result.stdout)

    def test_runner_isolates_r_configuration_without_mutating_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / 'tools/R_libs/R4.4.3').mkdir(parents=True)
            original = {'PATH': '/usr/bin', 'R_HOME': '/wrong/R',
                        'R_LIBS': '/wrong/library', 'R_LIBS_USER': '/wrong/user-library',
                        'R_LIBS_SITE': '/wrong/site-library'}
            before = original.copy()
            for base in ('', '/portable'):
                with self.subTest(base=base), mock.patch.object(medicell, 'REPO', tmp), \
                     mock.patch.object(medicell.subprocess, 'run') as run:
                    medicell.make_conda_runner(base)('R4.4.3', ['Rscript', '--version'], original)
                    child = run.call_args.kwargs['env']
                    for key in ('R_HOME', 'R_LIBS', 'R_LIBS_USER', 'R_LIBS_SITE'):
                        self.assertNotIn(key, child)
                    self.assertEqual(original, before)

    def test_real_runner_ignores_inherited_r_startup(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            profile = root / 'bad.Rprofile'
            profile.write_text('stop("Inherited R profile was loaded")\n')
            environ = root / 'bad.Renviron'
            environ.write_text('MC_POISONED_STARTUP=loaded\n')
            original = os.environ.copy()
            for key in ('R_HOME', 'R_LIBS', 'R_LIBS_USER', 'R_LIBS_SITE'):
                original[key] = str(root / 'wrong-R-library')
            original.update(R_PROFILE=str(profile), R_PROFILE_USER=str(profile),
                            R_ENVIRON=str(environ), R_ENVIRON_USER=str(environ))
            before = original.copy()
            env_root = Path(medicell.conda_exe()).resolve().parent.parent / 'envs'
            for name, package in [('R4.4.3', 'ENIGMA'), ('r3.6.3', 'peer')]:
                expr = ('stopifnot(Sys.getenv("MC_POISONED_STARTUP") == ""); '
                        'stopifnot(!any(grepl("wrong-R-library", .libPaths()))); '
                        'stopifnot(normalizePath(find.package("' + package + '")) == '
                        'normalizePath(file.path(.Library, "' + package + '")))')
                commands = [['Rscript', '-e', expr],
                            ['bash', '-c', 'Rscript -e "$1"', 'bash', expr]]
                for base in ('', str(env_root)):
                    for command in commands:
                        with self.subTest(name=name, base=base, entry=command[0]):
                            try:
                                medicell.make_conda_runner(base)(name, command, original)
                            except subprocess.CalledProcessError as error:
                                self.fail('Selected R inherited incompatible startup configuration: ' + str(error))
            self.assertEqual(original, before)

    @unittest.skipUnless(shutil.which('conda') or Path.home().joinpath('miniforge3/bin/conda').is_file(),
                         'Conda runtimes are required')
    def test_checker_rejects_empty_library(self):
        clean_env = {k: v for k, v in os.environ.items()
                     if k not in ('R_HOME', 'R_LIBS', 'R_LIBS_USER', 'R_LIBS_SITE')}
        with tempfile.TemporaryDirectory() as empty:
            for env, role, package in [('R4.4.3', 'enigma', 'ENIGMA'), ('r3.6.3', 'peer', 'peer')]:
                with self.subTest(env=env):
                    result = subprocess.run([medicell.conda_exe(), 'run', '-n', env, '--no-capture-output',
                                             'Rscript', '--vanilla', str(ROOT / 'script/check_runtime.R'),
                                             role, empty], env=clean_env, text=True,
                                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                    self.assertNotEqual(result.returncode, 0, result.stdout)
                    self.assertIn(package + ' is not installed in the selected R library', result.stdout)


if __name__ == '__main__':
    unittest.main()
