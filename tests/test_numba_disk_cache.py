from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from numba.core.caching import NullCache
from numba.core.registry import CPUDispatcher

from gritic import route_smc_numba


_SUBPROCESS_PROBE = r"""
import json
import os
from pathlib import Path
import sys
import warnings

import numpy as np
from numba.core.caching import NullCache
from numba.core.errors import NumbaWarning
from numba.core.registry import CPUDispatcher

mode = sys.argv[1]
warnings.simplefilter("always", NumbaWarning)
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always", NumbaWarning)
    from gritic import route_smc_numba

    kernels = [
        (val.py_func.__name__, val)
        for val in vars(route_smc_numba).values()
        if isinstance(val, CPUDispatcher)
    ]
    assert kernels

    if mode == "disabled":
        for fn_name, kernel in kernels:
            assert isinstance(kernel._cache, NullCache), fn_name
    else:
        expected_root = str(Path(os.environ["NUMBA_CACHE_DIR"]).resolve())
        for fn_name, kernel in kernels:
            assert not isinstance(kernel._cache, NullCache), fn_name
            assert kernel._cache._enabled, fn_name
            cache_path = str(Path(kernel._cache.cache_path).resolve())
            assert cache_path.startswith(expected_root), (fn_name, cache_path, expected_root)

    if mode == "pooled_first":
        route_smc_numba.ensure_pooled_kernels_compiled()
        route_smc_numba.ensure_route_kernel_compiled()
    else:
        route_smc_numba.ensure_route_kernel_compiled()
        route_smc_numba.ensure_pooled_kernels_compiled()

    dummy = route_smc_numba._dummy_route_target()
    status, logz, gains, wgd, shares = route_smc_numba._sample_route_population_numba(
        dummy, 8, np.random.default_rng(42), 0.7, route_smc_numba._MAX_STAGES
    )
    assert status == 0, status

    pooled = route_smc_numba.PooledWGDTarget(
        n_classes=1,
        alpha=route_smc_numba._ro([0.5], np.float64),
        class_share_offsets=route_smc_numba._ro(np.zeros(3, dtype=np.int64), np.int64),
        class_share_lengths=route_smc_numba._ro(np.ones(3, dtype=np.int64), np.int64),
        target0=dummy,
        target1=dummy,
        target2=dummy,
    )
    pooled_ll = route_smc_numba._eval_pooled_ll_batch_numba(
        pooled,
        np.array([[0.25], [0.75]], dtype=np.float64),
        np.array([[1.0], [1.0]], dtype=np.float64),
    )

    signature_counts = {n: len(k.signatures) for n, k in kernels}
    entry_names = (
        "_sample_route_population_numba",
        "_pooled_init_block_numba",
        "_pooled_prepare_stage_numba",
        "_pooled_stage_block_numba",
        "_pooled_check_decorrelated_numba",
        "_eval_pooled_ll_batch_numba",
        "_advance_pooled_chains_numba",
    )
    hits = sum(
        sum(getattr(route_smc_numba, name).stats.cache_hits.values())
        for name in entry_names
    )
    misses = sum(
        sum(getattr(route_smc_numba, name).stats.cache_misses.values())
        for name in entry_names
    )
    numba_warnings = [str(w.message) for w in caught if issubclass(w.category, NumbaWarning)]

print(json.dumps({
    "warnings": numba_warnings,
    "hits": hits,
    "misses": misses,
    "signature_counts": signature_counts,
    "logz": float(logz).hex(),
    "gains": gains.tobytes().hex(),
    "shares": shares.tobytes().hex(),
    "pooled_ll": pooled_ll.tobytes().hex(),
}))
"""


def _cache_files(directory: Path) -> list[Path]:
    return [
        path for path in directory.rglob("*")
        if path.is_file() and path.suffix in {".nbi", ".nbc"}
    ]


class NumbaDiskCacheTest(unittest.TestCase):
    def test_every_numba_kernel_uses_the_disk_cache(self):
        if os.environ.get("GRITIC_NUMBA_CACHE") == "0":
            self.skipTest("GRITIC_NUMBA_CACHE=0 disables disk caching in this environment")
        kernels = [k for k in vars(route_smc_numba).values() if isinstance(k, CPUDispatcher)]
        self.assertTrue(kernels)
        for kernel in kernels:
            with self.subTest(kernel=kernel.py_func.__name__):
                self.assertNotIsInstance(kernel._cache, NullCache)
                self.assertTrue(kernel._cache._enabled)

    def test_every_route_smc_numba_kernel_releases_gil(self):
        kernels = [
            value for value in vars(route_smc_numba).values()
            if isinstance(value, CPUDispatcher)
        ]
        self.assertGreater(len(kernels), 0)
        for kernel in kernels:
            with self.subTest(kernel=kernel.py_func.__name__):
                self.assertTrue(kernel.targetoptions.get('nogil'))

    def _base_env(self, home_dir: Path, cache_dir: Path, *, threads: int) -> dict[str, str]:
        env = dict(os.environ)
        env.pop("GRITIC_NUMBA_CACHE", None)
        env["HOME"] = str(home_dir)
        env["XDG_CACHE_HOME"] = str(home_dir / ".cache")
        env["MPLCONFIGDIR"] = str(home_dir / ".mpl")
        env["NUMBA_CACHE_DIR"] = str(cache_dir)
        env["NUMBA_CACHE_LOCATOR_CLASSES"] = "UserProvidedCacheLocator"
        env["NUMBA_NUM_THREADS"] = str(threads)
        return env

    def test_env_disable_uses_null_cache_and_writes_no_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            home_dir = root / "home"
            cache_dir = root / "cache"
            home_dir.mkdir()
            cache_dir.mkdir()
            env = self._base_env(home_dir, cache_dir, threads=1)
            env.pop("NUMBA_CACHE_LOCATOR_CLASSES", None)
            env["GRITIC_NUMBA_CACHE"] = "0"
            completed = subprocess.run(
                [sys.executable, "-c", _SUBPROCESS_PROBE, "disabled"],
                env=env,
                text=True,
                capture_output=True,
                check=True,
            )
            payload = json.loads(completed.stdout)
            self.assertEqual(payload["warnings"], [])
            self.assertEqual(_cache_files(cache_dir), [])
            self.assertEqual(_cache_files(home_dir), [])

    def test_cold_and_warm_cache_across_thread_counts_and_single_overload(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            home_dir = root / "home"
            cache_dir = root / "cache"
            home_dir.mkdir()
            cache_dir.mkdir()

            cold = subprocess.run(
                [sys.executable, "-c", _SUBPROCESS_PROBE, "route_first"],
                env=self._base_env(home_dir, cache_dir, threads=2),
                text=True,
                capture_output=True,
                check=True,
            )
            cold_payload = json.loads(cold.stdout)
            self.assertEqual(cold_payload["warnings"], [])
            self.assertGreater(cold_payload["misses"], 0)
            for name, count in cold_payload["signature_counts"].items():
                kernel = getattr(route_smc_numba, name)
                expected = 0 if kernel.targetoptions.get("inline") == "always" else 1
                self.assertEqual(count, expected, msg=f"{name} compiled {count} overloads")
            self.assertGreater(len(_cache_files(cache_dir)), 0)
            self.assertEqual(_cache_files(home_dir), [])

            warm = subprocess.run(
                [sys.executable, "-c", _SUBPROCESS_PROBE, "route_first"],
                env=self._base_env(home_dir, cache_dir, threads=1),
                text=True,
                capture_output=True,
                check=True,
            )
            warm_payload = json.loads(warm.stdout)
            self.assertEqual(warm_payload["warnings"], [])
            self.assertEqual(warm_payload["hits"], 7)
            self.assertEqual(warm_payload["misses"], 0)
            for field in ("logz", "gains", "shares", "pooled_ll"):
                self.assertEqual(warm_payload[field], cold_payload[field], msg=field)
            self.assertEqual(_cache_files(home_dir), [])

    def test_concurrent_cold_processes_produce_identical_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            home_dir = root / "home"
            cache_dir = root / "cache"
            home_dir.mkdir()
            cache_dir.mkdir()
            env = self._base_env(home_dir, cache_dir, threads=1)

            def run_one(order: str) -> dict:
                completed = subprocess.run(
                    [sys.executable, "-c", _SUBPROCESS_PROBE, order],
                    env=env,
                    text=True,
                    capture_output=True,
                    check=True,
                )
                return json.loads(completed.stdout)

            with ThreadPoolExecutor(max_workers=3) as pool:
                results = list(pool.map(run_one, ("route_first", "pooled_first", "route_first")))

            for payload in results:
                self.assertEqual(payload["warnings"], [])
                for field in ("logz", "gains", "shares", "pooled_ll"):
                    self.assertEqual(payload[field], results[0][field], msg=field)

    def test_read_only_package_and_user_cache_disables_disk_cache_with_warning(self):
        import shutil
        import stat
        import gritic

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pkg_parent = root / "pkg"
            pkg_dir = pkg_parent / "gritic"
            shutil.copytree(
                Path(gritic.__file__).resolve().parent,
                pkg_dir,
                ignore=shutil.ignore_patterns("__pycache__"),
            )
            ro_home = root / "ro_home"
            ro_home.mkdir()
            env = {
                "PATH": os.environ.get("PATH", ""),
                "HOME": str(ro_home),
                "XDG_CACHE_HOME": str(ro_home / "xdg"),
                "MPLCONFIGDIR": os.environ.get("MPLCONFIGDIR", "/tmp/mpl"),
                "PYTHONPATH": str(pkg_parent),
                "OMP_NUM_THREADS": "1",
                "OPENBLAS_NUM_THREADS": "1",
            }
            pkg_dir.chmod(stat.S_IRUSR | stat.S_IXUSR)
            ro_home.chmod(stat.S_IRUSR | stat.S_IXUSR)
            try:
                completed = subprocess.run(
                    [
                        sys.executable,
                        "-W",
                        "always",
                        "-c",
                        (
                            "import json, warnings\n"
                            "warnings.simplefilter('always')\n"
                            "with warnings.catch_warnings(record=True) as caught:\n"
                            "    import gritic.route_smc_numba as smc\n"
                            "print(json.dumps({"
                            "'disk_cache': smc.DISK_CACHE, "
                            "'warnings': [{'cat': w.category.__name__, 'msg': str(w.message)} for w in caught]"
                            "}))\n"
                        ),
                    ],
                    cwd=ro_home,
                    env=env,
                    text=True,
                    capture_output=True,
                    check=True,
                )
            finally:
                pkg_dir.chmod(stat.S_IRWXU)
                ro_home.chmod(stat.S_IRWXU)

            payload = json.loads(completed.stdout)
            self.assertFalse(payload["disk_cache"])
            self.assertTrue(
                any(
                    w["cat"] == "RuntimeWarning" and "Numba disk cache disabled" in w["msg"]
                    for w in payload["warnings"]
                ),
                msg=payload["warnings"],
            )


if __name__ == '__main__':
    unittest.main()
