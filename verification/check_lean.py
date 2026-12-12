"""Rebuild the local Lean modules, then inspect their kernel declarations."""

import concurrent.futures
import graphlib
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


# Collect the transitive dependencies once, sharing the visited set across
# declarations. The test includes private helpers and rejects even unused
# local axioms. The result says nothing about uninstantiated hypotheses.
AUDIT = """open Lean in
run_cmd do
  let env ← getEnv
  let names : Array Name := #[MODULES]
  let mut decls : Array Name := #[]
  for name in names do
    let some i := env.getModuleIdx? name
      | throwError "Missing module {name}"
    let data := env.header.moduleData[i.toNat]!
    for c in data.constants do
      if c.isAxiom then throwError "Local axiom {c.name}"
      if !c.isUnsafe then decls := decls.push c.name
  let (_, s) := ((decls.forM CollectAxioms.collect).run env).run {}
  for ax in s.axioms do
    unless #[`propext, `Classical.choice, `Quot.sound].contains ax do
      throwError "Unexpected axiom {ax}"
  logInfo m!"Checked {names.size} modules. The axiom dependencies of their safe declarations are {s.axioms}."
"""


def run_lean(work: Path, env: dict[str, str], name: str) -> None:
    command = ["lean", "-j2", "-o", name + ".olean", name + ".lean"]
    result = subprocess.run(command, env=env, cwd=work, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    if result.stdout:
        print(result.stdout, end="", flush=True)
    if result.returncode or "declaration uses 'sorry'" in result.stdout:
        raise RuntimeError(f"Lean failed on {name}")


def replay(work: Path, env: dict[str, str], name: str) -> int:
    # A separate process per module preserves the original import boundaries.
    # In particular, private declaration names can be shared across files.
    verifier = Path(__file__).resolve().with_name("kernel_replay.lean")
    command = ["lean", "-j2", "--run", str(verifier), name]
    result = subprocess.run(command, env=env, cwd=work, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    if result.returncode or not result.stdout.strip().isdigit():
        raise RuntimeError(f"Kernel replay failed on {name}\n{result.stdout}")
    return int(result.stdout.strip())


def check(source: Path, work: Path) -> None:
    files = {f.stem: f.read_text() for f in sorted(source.glob("*.lean"))}
    if not files or "Audit" in files:
        raise RuntimeError("Expected local Lean modules with no Audit.lean")
    dependencies = graphlib.TopologicalSorter()
    for name, code in files.items():
        (work / (name + ".lean")).write_text(code)
        imports = re.findall(r"^import\s+(\w+)", code, re.MULTILINE)
        dependencies.add(name, *(other for other in imports if other in files))

    # Search the temporary directory first so all local imports are fresh.
    env = dict(os.environ)
    paths = [str(Path(s).resolve()) for s in env["LEAN_PATH"].split(os.pathsep) if s]
    env["LEAN_PATH"] = os.pathsep.join([str(work), *paths])
    jobs = int(env.get("LEAN_JOBS", "4"))
    dependencies.prepare()
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        pending = {}
        while dependencies.is_active():
            for name in dependencies.get_ready():
                pending[pool.submit(run_lean, work, env, name)] = name
            completed, _ = concurrent.futures.wait(
                pending, return_when=concurrent.futures.FIRST_COMPLETED
            )
            for done in completed:
                done.result()
                name = pending.pop(done)
                dependencies.done(name)
                print(f"Built {name}", flush=True)

    imports = "import Lean\n" + "".join(f"import {n}\n" for n in files)
    names = ", ".join("`" + n for n in files)
    (work / "Audit.lean").write_text(imports + AUDIT.replace("MODULES", names))
    run_lean(work, env, "Audit")

    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        counts = pool.map(lambda name: replay(work, env, name), files)
        print(f"Kernel replay passed for {sum(counts)} declarations across {len(files)} modules.")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="schiffer-lean-") as temp:
        check(Path(sys.argv[1]), Path(temp))
