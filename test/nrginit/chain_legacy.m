Get[FileNameJoin[{sourceDir, "test", "nrginit", "chain_test_setup.m"}]];

loadWilson[{{"tri", "old"}, {"tridiag_method", "lanczos"}}];
check["explicit legacy selection", TRI == "old" && TRIDIAGMETHOD == "lanczos" && PREC == 1000 && !RKPW];
analytic = Table[(1 + 1/2)/2 2^(-n/2) (1 - 2^(-n-1))/Sqrt[(1 - 2^(-2n-1)) (1 - 2^(-2n-3))], {n, 0, 4}];
check["legacy flat-band analytic oracle", close[Flatten[xitable[1]], analytic] && close[Flatten[zetatable[1]], ConstantArray[0, 5]]];
Do[
  loadWilson[{{"tri", mode}, {"tridiag_method", "lanczos"}}];
  check[mode <> " explicit legacy seed", !RKPW && dothelanczos === dothelanczosold && PREC == 30 && !MachineNumberQ[xi[1][0]]],
  {mode, {"cpp", "none"}}];
loadWilson[{{"tri", "old"}, {"tridiag_method", "lanczos"}, {"bandrescale", "0"}}];
check["legacy bandrescale behavior unchanged", !RKPW && Max[Abs[Flatten[xitable[1]]]] == 0];

Block[{isSC, SYMTYPE = "SPU1", POLARIZED = True, CHANNELS = 2, COEFCHANNELS = 4},
  isSC[] := True;
  loadWilson[{{"tri", "old"}, {"bcsgap1", "!I/8"}, {"bcsgap2", "0.25"}, {"bcsgap3", "-0."}}];
  check["ordinary complex gaps in physical-channel order at every site", Table[Flatten[scdeltatable[a]], {a, 4}] ==
    (ConstantArray[#, 5] & /@ {I/8, 1/4, I/8, 1/4})];
  check["constant pairing has no anomalous hopping", Table[Flatten[sckappatable[a]], {a, 4}] == ConstantArray[0, {4, 5}]];
  loadWilson[{{"tri", "old"}, {"bcsgap", "0.5"}, {"bcsgap12", "+.00e-99"}}];
  check["scalar with zero padding in all spin blocks", Table[Flatten[scdeltatable[a]], {a, 4}] == ConstantArray[1/2, {4, 5}]];
  expectError["no mixed scalar and numbered gaps", loadWilson[{{"tri", "old"}, {"bcsgap", "0.5"}, {"bcsgap1", "0.125"}}], "not both"];
  Do[expectError["no nonliteral padding: " <> extra, loadWilson[{{"tri", "old"}, {"bcsgap", "0"}, {"bcsgap12", extra}}], "not a physical channel"],
    {extra, {"0.25", "1e-9999", "!0"}}];
  expectError["no partial physical set", loadWilson[{{"tri", "old"}, {"bcsgap1", "0"}}], "channel-complete"];
  Block[{hookfile},
    hookfile["hook_bcs"] := (gapdefined = True; scdelta[_][n_] := I (n+1); sckappa[_][_] = 1/2);
    loadWilson[{{"tri", "old"}}];
    check["ordinary pairing hook supplies tables", Flatten[scdeltatable[1]] == I Range[5] && Flatten[sckappatable[1]] == ConstantArray[1/2, 5]];
    expectError["no gap alongside pairing hook", loadWilson[{{"tri", "old"}, {"bcsgap", "0"}}], "hook_bcs"];
  ];
  CHANNELS = COEFCHANNELS = 1; POLARIZED = False;
  expectError["an unset gap is not a normal bath", loadWilson[{{"tri", "old"}}], "requires bcsgap"];
  loadWilson[{{"tri", "old"}, {"bcsgap", "0"}}];
  check["zero gap is normal", Flatten[scdeltatable[1]] == ConstantArray[0, 5]];
  Block[{SYMTYPE = "P"},
    loadWilson[{{"tri", "old"}}];
    check["ordinary unset gap is normal if pairing is optional", Flatten[scdeltatable[1]] == ConstantArray[0, 5]]];
  Block[{ImportTable, option},
    option[name_] := name == "COMPLEX";
    ImportTable["xi.dat"] = ImportTable["zeta.dat"] = ConstantArray[1, 5];
    ImportTable["scdelta.dat"] = I Range[5]; ImportTable["sckappa.dat"] = Range[0, 4];
    loadWilson[{{"tri", "manual_nambu_new"}}];
    check["unset constants preserve manual pairing tables", Flatten[scdeltatable[1]] == I Range[5] && Flatten[sckappatable[1]] == Range[0, 4]];
    expectError["no gap alongside manual pairing tables", loadWilson[{{"tri", "manual_nambu_new"}, {"bcsgap1", "0"}}], "manual_nambu_new"];
  ];
];

Print["legacy chain failures: ", failures];
If[failures == 0, True, $Failed]
