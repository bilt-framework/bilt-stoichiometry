"""Isolate cold and warm Bilt evaluation requests in bounded processes."""

import argparse
import cProfile
import faulthandler
import pstats
import subprocess
import sys
from collections.abc import Callable
from math import isclose
from statistics import median
from time import perf_counter

from bilt import Implementation, Interface, equation, field, system
from bilt.units import UNITLESS, mole, second

from bilt_stoichiometry.models import MolarFlow
from examples.rwgs.model import (
    ONE,
    Ratio,
    carbon_conversion,
    carbon_feed,
    carbon_recycle,
    carbon_remaining,
    rwgs,
    rwgs_process,
)

FLOW = mole / second
CONDITIONS = {
    "conversion": 0.5 * UNITLESS,
    "selectivity": 0.8 * UNITLESS,
    "co2_recycle_fraction": 0.5 * UNITLESS,
    "h2_recycle_fraction": 0.5 * UNITLESS,
    "syngas_ratio": 2.0 * UNITLESS,
}


@system
class CarbonLoop(metaclass=Interface):
    fresh_co2: MolarFlow = field()
    reactor_co2: MolarFlow = field()
    recycled_co2: MolarFlow = field()
    unreacted_co2: MolarFlow = field()
    converted_co2: MolarFlow = field()
    conversion: Ratio = field()
    co2_recycle_fraction: Ratio = field()


@equation
def eliminated_carbon_feed(
    fresh_co2: MolarFlow, reactor_co2: MolarFlow, conversion: Ratio, co2_recycle_fraction: Ratio
) -> bool:
    return fresh_co2 == reactor_co2 * (ONE - co2_recycle_fraction * (ONE - conversion))


coupled_loop = Implementation(CarbonLoop, [carbon_feed, carbon_remaining, carbon_recycle, carbon_conversion])
eliminated_loop = Implementation(
    CarbonLoop,
    [eliminated_carbon_feed, carbon_remaining, carbon_recycle, carbon_conversion],
)


def carbon_request(implementation: Implementation) -> float:
    with implementation:
        value = CarbonLoop(
            fresh_co2=20 * FLOW,
            conversion=CONDITIONS["conversion"],
            co2_recycle_fraction=CONDITIONS["co2_recycle_fraction"],
        ).reactor_co2
    return float(value.convert_to(FLOW).value)


def process_request(port: str, *, inverse: bool = False) -> float | list[float]:
    inputs = {"rwgs_extent": (32 / 3) * FLOW} if inverse else {"fresh_co2": 20 * FLOW}
    with rwgs_process:
        value = getattr(rwgs(**CONDITIONS, **inputs), port).convert_to(FLOW)
    if port in {"changes", "outlet", "fresh", "product"}:
        return value.values.tolist()
    return float(value.value)


# Canonical species order: CH4, CO, CO2, H2, H2O.
CASES: dict[str, tuple[Callable[[], float | list[float]], float | list[float]]] = {
    "carbon-eliminated": (lambda: carbon_request(eliminated_loop), 80 / 3),
    "carbon-coupled": (lambda: carbon_request(coupled_loop), 80 / 3),
    "process-carbon": (lambda: process_request("reactor_co2"), 80 / 3),
    "process-extent": (lambda: process_request("rwgs_extent"), 32 / 3),
    "process-changes": (lambda: process_request("changes"), [8 / 3, 32 / 3, -40 / 3, -64 / 3, 16]),
    "process-hydrogen": (lambda: process_request("reactor_h2"), 64),
    "process-outlet": (lambda: process_request("outlet"), [8 / 3, 32 / 3, 40 / 3, 128 / 3, 16]),
    "process-fresh": (lambda: process_request("fresh"), [0, 0, 20, 128 / 3, 0]),
    "process-product": (lambda: process_request("product"), [0, 32 / 3, 0, 64 / 3, 0]),
    "process-inverse": (lambda: process_request("fresh_co2", inverse=True), 20),
}


def check_result(actual: float | list[float], expected: float | list[float]) -> None:
    actual_values = actual if isinstance(actual, list) else [actual]
    expected_values = expected if isinstance(expected, list) else [expected]
    assert len(actual_values) == len(expected_values), (actual, expected)
    for a, b in zip(actual_values, expected_values, strict=True):
        assert isclose(a, b, rel_tol=1e-8, abs_tol=1e-8), (actual, expected)


def worker(case: str) -> None:
    request, expected = CASES[case]
    faulthandler.dump_traceback_later(5, repeat=True)
    try:
        print(f"Starting {case}", flush=True)
        profile = cProfile.Profile()
        started = perf_counter()
        result = profile.runcall(request)
        cold = perf_counter() - started
        check_result(result, expected)
        print(f"Cold (profiled): {cold:.6f} s; result={result}", flush=True)
        stats = pstats.Stats(profile, stream=sys.stdout).strip_dirs().sort_stats("cumulative")
        stats.print_stats(15)
        stats.print_stats(
            "candidate_assignments|analyse_expanded|find_matching|settle_assignments|realize_linear_block"
        )
        times = []
        for _ in range(3):
            started = perf_counter()
            result = request()
            times.append(perf_counter() - started)
            check_result(result, expected)
        print(f"Warm (fresh system instances): median {median(times):.6f} s; samples={times}", flush=True)
    finally:
        faulthandler.cancel_dump_traceback_later()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASES, help="Run only one isolated request")
    parser.add_argument("--timeout", type=float, default=12.0, help="Wall-clock limit per worker, in seconds")
    parser.add_argument("--worker", choices=CASES, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        worker(args.worker)
        return 0
    if args.timeout <= 0:
        parser.error("--timeout must be positive")

    statuses = {}
    cases = (args.case,) if args.case else CASES
    for case in cases:
        print(f"\n=== {case} ===", flush=True)
        try:
            result = subprocess.run(
                [sys.executable, "-u", "-m", "scripts.profile_rwgs", "--worker", case],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=args.timeout,
                check=False,
            )
        except subprocess.TimeoutExpired as error:
            output = error.stdout or b""
            print(output.decode(errors="replace") if isinstance(output, bytes) else output, flush=True)
            statuses[case] = f"TIMEOUT ({args.timeout:g} s)"
        else:
            print(result.stdout, flush=True)
            statuses[case] = "COMPLETED" if result.returncode == 0 else f"ERROR (exit {result.returncode})"
        print(f"{case}: {statuses[case]}", flush=True)
    print("\n=== Summary ===")
    for case, status in statuses.items():
        print(f"{case}: {status}")
    # Timeouts are evidence, not successful solves. The normal test suite is
    # still mandatory. Unexpected exceptions and incorrect results fail this probe.
    return int(any(status.startswith("ERROR") for status in statuses.values()))


if __name__ == "__main__":
    sys.exit(main())
