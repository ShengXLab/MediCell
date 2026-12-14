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
        self.assertIn('imlatools', result.stdout)
        self.assertIn('R3.6.3', result.stdout)
        conflict = subprocess.run(['bash', str(ROOT / 'setup.sh'), '--peer-env', 'imlatools', '--check-only'],
                                  text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        self.assertNotEqual(conflict.returncode, 0, conflict.stdout)
        self.assertIn('PEER requires a separate R 3.6.3 environment', conflict.stdout)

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
            (Path(tmp) / 'tools/R_libs/imlatools').mkdir(parents=True)
            original = {'PATH': '/usr/bin', 'R_HOME': '/wrong/R',
                        'R_LIBS': '/wrong/library', 'R_LIBS_USER': '/wrong/user-library',
                        'R_LIBS_SITE': '/wrong/site-library',
                        'LD_LIBRARY_PATH': '/wrong/ld'}
            before = original.copy()
            for base in ('', '/portable'):
                with self.subTest(base=base), mock.patch.object(medicell, 'REPO', tmp), \
                     mock.patch.object(medicell.subprocess, 'run') as run:
                    medicell.make_conda_runner(base)('imlatools', ['Rscript', '--version'], original)
                    child = run.call_args.kwargs['env']
                    for key in ('R_HOME', 'R_LIBS', 'R_LIBS_USER', 'R_LIBS_SITE',
                                'LD_LIBRARY_PATH'):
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
            original['LD_LIBRARY_PATH'] = str(root / 'wrong-ld-library')
            original.update(R_PROFILE=str(profile), R_PROFILE_USER=str(profile),
                            R_ENVIRON=str(environ), R_ENVIRON_USER=str(environ))
            before = original.copy()

            def resolve_env_base(env_name):
                for candidate in medicell.conda_env_roots():
                    if (Path(candidate) / env_name / 'bin').is_dir():
                        return Path(candidate)
                conda_path = shutil.which(medicell.conda_exe()) or medicell.conda_exe()
                return Path(conda_path).resolve().parent.parent / 'envs'

            for name, package in [('imlatools', 'ENIGMA'), ('R3.6.3', 'peer')]:
                expr = ('stopifnot(Sys.getenv("MC_POISONED_STARTUP") == ""); '
                        'stopifnot(!any(grepl("wrong-R-library", .libPaths()))); '
                        'stopifnot(normalizePath(find.package("' + package + '")) == '
                        'normalizePath(file.path(.Library, "' + package + '")))')
                commands = [['Rscript', '-e', expr],
                            ['bash', '-c', 'Rscript -e "$1"', 'bash', expr]]
                for base in ('', str(resolve_env_base(name))):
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
                     if k not in ('R_HOME', 'R_LIBS', 'R_LIBS_USER', 'R_LIBS_SITE', 'LD_LIBRARY_PATH')}
        with tempfile.TemporaryDirectory() as empty:
            for env, role, package in [('imlatools', 'enigma', 'ENIGMA'), ('R3.6.3', 'peer', 'peer')]:
                with self.subTest(env=env):
                    result = subprocess.run([medicell.conda_exe(), 'run', '-n', env, '--no-capture-output',
                                             'Rscript', '--vanilla', str(ROOT / 'script/check_runtime.R'),
                                             role, empty], env=clean_env, text=True,
                                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                    self.assertNotEqual(result.returncode, 0, result.stdout)
                    self.assertIn(package + ' is not installed in the selected R library', result.stdout)

    def test_conda_env_roots_and_lincs_resolution(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            envs_dir = root / 'envs_dir'
            (envs_dir / 'r_4.6.1/lib/R/library/fgsea').mkdir(parents=True)
            portable = root / 'portable'
            (portable / 'imlatools/lib/R/library').mkdir(parents=True)
            with mock.patch.dict(os.environ, {'CONDA_ENVS_DIRS': str(envs_dir), 'CONDA_ENVS_PATH': ''}):
                self.assertIn(str(envs_dir), medicell.conda_env_roots())
                self.assertEqual(medicell.resolve_lincs_env('', ''), 'r_4.6.1')
                self.assertEqual(medicell.resolve_lincs_env(str(portable), ''), 'imlatools')

    def test_missing_env_base_fails_fast(self):
        with tempfile.TemporaryDirectory() as tmp:
            bad_base = Path(tmp) / 'missing_base'
            out_twas = Path(tmp) / 'out_twas'
            out_lincs = Path(tmp) / 'out_lincs'
            with self.assertRaises(SystemExit) as ctx_twas:
                medicell.run_twas_mode([
                    '--output-dir', str(out_twas),
                    '--step', 'metaGWAS',
                    '--gwas-profile', 'sle-legacy-pbmc',
                    '--cell-type', 'CD4T',
                    '--chromosome', '10',
                    '--env-base', str(bad_base),
                ])
            self.assertIn('--env-base runtime not found', str(ctx_twas.exception))
            self.assertFalse(out_twas.exists())
            with self.assertRaises(SystemExit) as ctx_lincs:
                medicell.run_lincs_mode([
                    '--output-dir', str(out_lincs),
                    '--step', 'prepLincs',
                    '--env-base', str(bad_base),
                ])
            self.assertIn('--env-base runtime not found', str(ctx_lincs.exception))
            self.assertFalse(out_lincs.exists())

    def test_metagwas_dispatches_to_py_env(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / 'out'
            runner = mock.Mock()
            with mock.patch.object(medicell, 'make_conda_runner', return_value=runner):
                medicell.run_twas_mode([
                    '--output-dir', str(out),
                    '--step', 'metaGWAS',
                    '--gwas-profile', 'sle-legacy-pbmc',
                    '--cell-type', 'CD4T',
                    '--chromosome', '10',
                ])
            runner.assert_called_once()
            self.assertEqual(runner.call_args[0][0], 'imlatools')

    def test_installer_download_retries_and_rejects_corrupt_gzip(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bindir = root / 'bin'
            bindir.mkdir()
            calls_log = root / 'curl_calls.txt'
            python_shim = bindir / 'python'
            python_shim.write_text(f'#!/usr/bin/env bash\nexec "{sys.executable}" "$@"\n')
            python_shim.chmod(0o755)
            conda_shim = bindir / 'conda'
            conda_shim.write_text(
                '#!/usr/bin/env bash\n'
                'if [[ "$1" == "run" ]]; then\n'
                '    shift\n'
                '    while (($#)); do\n'
                '        case "$1" in\n'
                '            -n) shift 2 ;;\n'
                '            --no-capture-output) shift; break ;;\n'
                '            *) shift ;;\n'
                '        esac\n'
                '    done\n'
                '    if [[ "$1" == "Rscript" ]]; then exit 1; fi\n'
                '    exec "$@"\n'
                'fi\n'
                'exit 0\n'
            )
            conda_shim.chmod(0o755)
            curl_shim = bindir / 'curl'
            curl_shim.write_text(
                f'#!/usr/bin/env bash\n'
                f'if [[ -n "${{LD_LIBRARY_PATH:-}}" ]]; then echo "LD_LIBRARY_PATH leaked" >&2; exit 99; fi\n'
                f'echo call >> "{calls_log}"\n'
                f'out=""\n'
                f'while (($#)); do\n'
                f'    if [[ "$1" == "--output" ]]; then out="$2"; shift 2; else shift; fi\n'
                f'done\n'
                f'printf "not-a-valid-gzip" > "$out"\n'
                f'exit 0\n'
            )
            curl_shim.chmod(0o755)
            env = os.environ.copy()
            env['CONDA_EXE'] = str(conda_shim)
            env['PATH'] = f"{bindir}:{env.get('PATH', '')}"
            env['LD_LIBRARY_PATH'] = '/nonexistent/poisoned/lib'
            result = subprocess.run(
                ['bash', str(ROOT / 'setup.sh'), '--skip-env-create', '--reinstall'],
                env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            )
            self.assertNotEqual(result.returncode, 0, result.stdout)
            self.assertIn('Failed to download valid source archive', result.stdout)
            self.assertNotIn('LD_LIBRARY_PATH leaked', result.stdout)
            self.assertNotIn('EOFError', result.stdout)
            self.assertEqual(len(calls_log.read_text().splitlines()), 3)


if __name__ == '__main__':
    unittest.main()
