import Lean.Replay

/-!
Individually recheck a project's local compiled module against its own
imports. Lean's replay sends declarations to the kernel, regenerates
constructors and recursors, and compares them with the stored versions.
The Python runner has freshly built every local prerequisite.
-/

open Lean

def main (args : List String) : IO Unit := do
  let [file] := args | throw <| IO.userError "Expected one local module name"
  initSearchPath (← findSysroot)
  let (data, _) ← readModuleData (System.FilePath.mk (file ++ ".olean"))
  let env ← importModules data.imports {} (trustLevel := 0)
  if (env.getModuleIdx? file.toName).isSome then
    throw <| IO.userError s!"The starting environment already imports {file}"
  let mut decls : Std.HashMap Name ConstantInfo := {}
  for c in data.constants do
    if c.isAxiom then throw <| IO.userError s!"Local axiom {c.name}"
    if !c.isUnsafe && !c.isPartial then
      if decls.contains c.name || env.contains c.name then
        throw <| IO.userError s!"Duplicate declaration {c.name}"
      decls := decls.insert c.name c
  let checked ← env.replay decls
  for (n, _) in decls do
    unless checked.contains n do
      throw <| IO.userError s!"Missing declaration {n}"
  IO.println decls.size
