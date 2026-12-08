(* The neighboring twists use fresh kernels because Wilson-chain functions cache their values. *)

adaptiveSnapshot[] := Module[{blocks, chain},
  blocks = Table[{inv, Hash[bazavc[inv], "SHA256"], N[ham[inv] /. params]}, {inv, subspaces}];
  chain = If[TRI == "cpp", Rest[maketritables[]], Rest[makedisctables[]]];
  {blocks, chain}
];

adaptiveFingerprint[file_] := Fold[
  BitAnd[BitXor[#1, #2] 1099511628211, 2^64 - 1] &, 14695981039346656037, BinaryReadList[file, "Byte"]];

adaptivePublish[file_, table_] := Module[
  {h, z1, z2, a, b, w1, w2, fingerprint, seed, base, first, second, tables, dir, kernel, probe, fail, staged},
  If[!MemberQ[{"old", "rkpw", "cpp"}, TRI] || WILSONCHAIN != "legacy" ||
     Ninit != 0 || COEFCHANNELS != CHANNELS || POLARIZED || POL2x2 || RUNGS || FLOQUET ||
     paramdefaultbool["substeps", False] || paramdefaultnum["accumulation", 0] != 0,
    MyError["Adaptive broadening requires a site-zero seed and regular scalar Wilson chains. ",
      "Supply dhdz.in directly for imported chains."]];
  h = paramdefaultnum["adaptive_dz", 0.0001];
  If[!TrueQ[0 < z <= 1 && 0 < h <= 0.25], MyError["Require 0 < z <= 1 and 0 < adaptive_dz <= 0.25."]];
  {z1, z2} = Which[z - h <= 0, {z + h, z + 2 h}, z + h > 1, {z - h, z - 2 h}, True, {z - h, z + h}];
  If[!TrueQ[0 < z1 <= 1 && 0 < z2 <= 1 && z1 != z && z2 != z && z1 != z2],
    MyError["The neighboring twists are not representable. Increase adaptive_dz."]];
  {a, b} = {z1 - z, z2 - z};
  {w1, w2} = {-b/(a (a - b)), -a/(b (b - a))};
  kernel = Environment["NRG_INIT_KERNEL"];
  If[!StringQ[kernel] || kernel == "", kernel = "math"];
  dir = CreateDirectory[FileNameJoin[{Directory[], ".dhdz-" <> CreateUUID[]}]];
  fail[msg_] := (DeleteDirectory[dir, DeleteContents -> True]; MyError[msg]);
  probe[zi_] := Module[{recipe, output, process},
    recipe = FileNameJoin[{dir, "probe.m"}];
    output = FileNameJoin[{dir, "snapshot.m"}];
    If[FileExistsQ[output], DeleteFile[output]];
    Export[recipe, "NRGDIR = " <> ToString[NRGDIR, InputForm] <> ";\n" <>
      "NRGAdaptiveProbe = " <> ToString[<|"z" -> zi, "Nmax" -> Nmax,
        "DISCNMAX" -> If[TRI == "cpp", TRUEDISCNMAX, DISCNMAX], "mMAX" -> mMAX, "output" -> output|>, InputForm] <> ";\n" <>
      "Get[FileNameJoin[{NRGDIR, \"nrginit.m\"}]];\n", "Text"];
    process = RunProcess[{kernel, If[MemberQ[$CommandLine, "-noinit"], "-noinit", Nothing], "-noprompt", "-script", recipe}];
    If[!AssociationQ[process] || process["ExitCode"] != 0 || !FileExistsQ[output],
      If[AssociationQ[process], Print[process["StandardOutput"], process["StandardError"]]];
      fail["Failed to evaluate a neighboring z in the initializer."]];
    Get[output]
  ];
  base = adaptiveSnapshot[];
  first = probe[z1];
  second = probe[z2];
  If[!SameQ[base[[1, All, 1 ;; 2]], first[[1, All, 1 ;; 2]], second[[1, All, 1 ;; 2]]],
    fail["Neighboring z runs changed the seed sectors or the ordered seed basis."]];
  seed = MapThread[Function[{m, p, q}, Module[{inv, derivative, rotated},
    inv = m[[1]];
    derivative = w1 (p[[3]] - m[[3]]) + w2 (q[[3]] - m[[3]]);
    rotated = mattransform[derivative, {inv, inv}];
    rotated = (rotated + ConjugateTranspose[rotated])/2;
    If[!iscomplex, rotated = Re[rotated]];
    Join[{Append[inv, dim[inv]]}, (Flatten[({Re[#], Im[#]} & /@ #)] & /@ rotated)]
  ]], {base[[1]], first[[1]], second[[1]]}];
  tables = If[TRI == "cpp",
    Join[{{"stars", z1, z2}}, first[[2]], second[[2]]],
    Join[{{"chain"}}, MapIndexed[
      If[Mod[First[#2] - 1, DISCNMAX + 2] == 0, #1,
        w1 (first[[2, First[#2]]] - #1) + w2 (second[[2, First[#2]]] - #1)] &, base[[2]]]]];
  staged = FileNameJoin[{dir, "data"}];
  If[exportTableFast[staged, table] === $Failed, fail["Cannot stage data for adaptive broadening."]];
  fingerprint = adaptiveFingerprint[staged];
  If[exportTableFast[FileNameJoin[{dir, "dhdz.in"}], Join[
      {{"NRGLJUBLJANA-DHDZ", 1}, {fingerprint, z, lambda, bandrescale, SYMTYPE, CHANNELS, Nmax}, {"seed", nrsub}},
      Join @@ seed, tables]] === $Failed, fail["Cannot write dhdz.in."]];
  If[RenameFile[FileNameJoin[{dir, "dhdz.in"}], "dhdz.in", OverwriteTarget -> True] === $Failed ||
     RenameFile[staged, file, OverwriteTarget -> True] === $Failed, fail["Cannot publish adaptive solver input."]];
  DeleteDirectory[dir, DeleteContents -> True];
];
