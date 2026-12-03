#!/usr/bin/env python3
"""Run Zielonka's recursive algorithm and the extremal-prices solvers on the benchmark games.

Every run is one record with the fields of ggg's extra/scripts/benchmark.sh (solver, game, type, status, time,
vertices, edges, timestamp), so that ggg's plot scripts read the results too, plus:

- wall_time: seconds until the process ended, also for runs that did not succeed;
- statistics: the solver's statistics (for the extremal-prices solvers lp_solves, time_lp and time_algorithm, in
  milliseconds, among others);
- error: the solver's message, for runs that did not succeed.

Statuses: success (winning regions equal to the reference solver's, recursive), timeout, rejected (the solver's own
check found its answer wrong; exit code 1), undecided (a search ended at price 0, so the solver gave no answer; exit
code 1), wrong (regions differ from the reference's; never expected, since the solvers check their answers), failed
(any other error), skipped (no game of a smaller vertex count was solved).

The extremal-prices solvers run with --depth 1 --probes 3 --root-factor 0: the paper's schedule needs about 10^29
probes for a single vertex, and this one gives no guarantee, hence the rejected answers.
"""

import argparse
import concurrent.futures
import json
import re
import subprocess
import sys
import threading
import time
from pathlib import Path

SCHEDULE = ["--depth", "1", "--probes", "3", "--root-factor", "0"]
REFERENCE = "recursive"


def solvers(ggg_bin, bin_dir):
    """The solvers in the order of the results: name -> command (without the game)."""
    return {
        REFERENCE: [str(Path(ggg_bin) / "ggg_parity_solver_recursive")],
        "extremal_prices": [str(Path(bin_dir) / "ggg_parity_solver_extremal_prices")] + SCHEDULE,
        "extremal_prices_paper_opt": [str(Path(bin_dir) / "ggg_parity_solver_extremal_prices_paper_opt")] + SCHEDULE,
        "extremal_prices_extended": [str(Path(bin_dir) / "ggg_parity_solver_extremal_prices_extended")] + SCHEDULE,
    }


def count_dot(path):
    """Vertices and edges of a DOT game, counted as ggg's benchmark.sh does."""
    vertices = edges = 0
    for line in path.read_text().splitlines():
        if "digraph" in line:
            continue
        if "->" in line:
            edges += 1
        elif re.search(r"\[.*\]", line):
            vertices += 1
    return vertices, edges


def run(command, game, timeout):
    """Run a solver on a game; returns (status, time in seconds or None, wall seconds, output or None, error)."""
    begin = time.monotonic()
    try:
        done = subprocess.run(command + ["-f", "json", str(game)], capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return "timeout", float(timeout), time.monotonic() - begin, None, ""
    wall = time.monotonic() - begin
    if done.returncode != 0:
        message = (done.stderr.strip() or done.stdout.strip()).splitlines()
        message = message[-1] if message else "exit code %d" % done.returncode
        if "the answer does not check" in message:
            status = "rejected"
        elif "returned price 0" in message:
            status = "undecided"
        else:
            status = "failed"
        return status, None, wall, None, message
    try:
        output = json.loads(done.stdout)
        return "success", output["time_solve"] / 1000.0, wall, output, ""
    except (ValueError, KeyError) as error:
        return "failed", None, wall, None, "unreadable output: %s" % error


class Benchmark:
    def __init__(self, args):
        self.args = args
        self.commands = solvers(args.ggg_bin, args.bin)
        if args.solvers:
            unknown = set(args.solvers) - set(self.commands)
            if unknown:
                sys.exit("unknown solvers: %s (known: %s)" % (", ".join(sorted(unknown)), ", ".join(self.commands)))
        names = [REFERENCE] + [s for s in self.commands if s != REFERENCE and (not args.solvers or s in args.solvers)]
        self.commands = {name: self.commands[name] for name in names}
        self.games = sorted(Path(args.games).glob("*.dot"))
        if not self.games:
            sys.exit("no .dot games in %s" % args.games)
        self.sizes = {}
        for game in self.games:
            self.sizes.setdefault(count_dot(game)[0], []).append(game)
        self.lock = threading.Lock()
        self.records = {}
        if args.resume and Path(args.output).exists():
            for record in json.loads(Path(args.output).read_text()):
                if record["status"] != "skipped":
                    self.records[(record["solver"], record["game"])] = record
        self.reference = {}
        self.pool = concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs)

    def save(self):
        order = {name: i for i, name in enumerate(self.commands)}
        records = sorted(self.records.values(), key=lambda r: (order.get(r["solver"], len(order)), r["game"]))
        Path(self.args.output).parent.mkdir(parents=True, exist_ok=True)
        text = "[\n" + ",\n".join("  " + json.dumps(r, sort_keys=False) for r in records) + "\n]\n"
        Path(self.args.output).write_text(text)

    def record(self, solver, game, status, seconds, wall, output, error):
        vertices, edges = count_dot(game)
        seconds = None if seconds is None else round(seconds, 9)
        record = {"solver": solver, "game": game.stem, "type": "parity", "status": status, "time": seconds,
                  "vertices": vertices, "edges": edges, "timestamp": int(time.time())}
        if wall is not None:
            record["wall_time"] = round(wall, 3)
        if output is not None:
            record["statistics"] = output.get("statistics", {})
        if error:
            record["error"] = error
        with self.lock:
            self.records[(solver, game.stem)] = record
            self.save()
        if status != "skipped":
            print("%-27s %-8s %-8s %8.2f s" % (solver, game.stem, status, wall), flush=True)
        return record

    def solve(self, solver, game):
        known = self.records.get((solver, game.stem))
        if known is not None:
            return known
        status, seconds, wall, output, error = run(self.commands[solver], game, self.args.timeout)
        if status == "success" and solver != REFERENCE:
            regions = output.get("solution", {}).get("winning_regions")
            if regions != self.reference.get(game.stem):
                status, error = "wrong", "winning regions differ from %s's" % REFERENCE
        return self.record(solver, game, status, seconds, wall, output, error)

    def reference_regions(self):
        """Solve every game with the reference solver first and keep its regions."""
        for game in self.games:
            status, _, wall, output, error = run(self.commands[REFERENCE], game, self.args.timeout)
            if status != "success":
                sys.exit("%s failed on %s: %s" % (REFERENCE, game, error or status))
            self.reference[game.stem] = output["solution"]["winning_regions"]
            if (REFERENCE, game.stem) not in self.records:
                self.record(REFERENCE, game, status, output["time_solve"] / 1000.0, wall, output, "")

    def by_size(self, solver):
        """One solver, vertex count by vertex count; larger counts are skipped once no game of a count is solved."""
        solved = True
        for n in sorted(self.sizes):
            if not solved:
                for game in self.sizes[n]:
                    self.record(solver, game, "skipped", None, None, None, "")
                continue
            runs = [self.pool.submit(self.solve, solver, game) for game in self.sizes[n]]
            solved = any(r.result()["status"] == "success" for r in runs)

    def main(self):
        self.reference_regions()
        drivers = [threading.Thread(target=self.by_size, args=(s,)) for s in self.commands if s != REFERENCE]
        for driver in drivers:
            driver.start()
        for driver in drivers:
            driver.join()
        self.pool.shutdown()
        self.save()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--ggg-bin", required=True, help="ggg's build/bin (ggg_parity_solver_recursive)")
    parser.add_argument("--bin", default="build/bin", help="this repository's build/bin (default: build/bin)")
    parser.add_argument("--games", default=str(Path(__file__).parent / "games"), help="directory of .dot games")
    parser.add_argument("-o", "--output", default=str(Path(__file__).parent / "results" / "results.json"))
    parser.add_argument("--timeout", type=float, default=300, help="seconds per run (default: 300)")
    parser.add_argument("--jobs", type=int, default=4, help="runs at the same time (default: 4)")
    parser.add_argument("--solvers", nargs="+", help="extremal-prices solvers to run (default: all three)")
    parser.add_argument("--resume", action="store_true", help="keep the runs already in the output file")
    Benchmark(parser.parse_args()).main()


if __name__ == "__main__":
    main()
