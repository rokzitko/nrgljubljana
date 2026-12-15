check[label_, ok_] := If[!TrueQ[ok], Print["FAILED: ", label]; Exit[1]];

numbers[line_] := ToExpression /@ StringSplit[StringReplace[line, {"e" -> "*^", "E" -> "*^"}]];
readSeed[file_] := Module[{lines, content, offset = 2, count, sectors, qn, dimension, energies, ground},
  lines = DeleteCases[StringTrim /@ ReadList[file, Record], ""];
  content = Select[lines, !StringStartsQ[#, "#"] &];
  count = Last[numbers[First[content]]];
  check[{file, "nonempty seed"}, IntegerQ[count] && count > 0];
  sectors = Table[
    qn = numbers[content[[offset]]];
    dimension = First[numbers[content[[offset + 1]]]];
    energies = numbers[content[[offset + 2]]];
    check[{file, qn, "energy count"}, Length[energies] == dimension && VectorQ[energies, NumericQ]];
    offset += 3;
    {qn, energies},
    {count}];
  ground = First[numbers[content[[First[FirstPosition[content, "e"]] + 1]]]];
  <|"sectors" -> sectors, "ground" -> ground, "complex" -> MemberQ[lines, "# COMPLEX"]|>
];

checkEnergies[label_, actual_, expected_] := check[
  {label, "actual" -> actual, "expected" -> expected},
  Length[actual] == Length[expected] && Max[Abs[Sort[actual] - Sort[expected]]] < 2 10^-12
];

checkManualHybridization[seed_, oneParticle_] := Module[{levels, expected, sectors, ground},
  levels = Eigenvalues[N[oneParticle]];
  ground = Total[Select[levels, Negative]];
  sectors = seed["sectors"];
  check["manual hybridization charge sectors", Sort[sectors[[All, 1]]] == List /@ Range[-2, 2]];
  Do[
    expected = (Total /@ Subsets[levels, {charge + 2}]) - ground;
    checkEnergies[{"manual hybridization", charge}, First[Cases[sectors, {{charge}, e_} :> e]], expected],
    {charge, -2, 2}];
];

(* Fock basis for the dot and two bath orbitals. Bit pairs are (up, down)
   and annihilation carries the sign of the preceding occupied bits. *)
annihilator[mode_] := SparseArray[
  Table[If[BitGet[state, mode] == 1,
    {state - 2^mode + 1, state + 1} -> (-1)^DigitCount[BitAnd[state, 2^mode - 1], 2, 1],
    Nothing], {state, 0, 63}], {64, 64}];

checkSuperconductingSeed[seed_, complexSDS_] := Module[
  {destroy, create, occupation, identity, dotCharge, bath, dot, tunnel, pair,
   hamiltonian, alternative, ground, sectors, projection, block, expected, actual},
  destroy = annihilator /@ Range[0, 5];
  create = ConjugateTranspose /@ destroy;
  occupation = MapThread[Dot, {create, destroy}];
  identity = IdentityMatrix[64, SparseArray];
  dotCharge = occupation[[1]] + occupation[[2]];
  dot = 11/100 dotCharge + 9/50 (dotCharge - identity).(dotCharge - identity);
  pair[up_, down_] := create[[up]].create[[down]] + destroy[[down]].destroy[[up]];
  (* SDS: opposite gaps in the even and odd channels; COMPLEXSDS: the leads' own gaps. *)
  bath = -23/100 (Total[occupation[[3 ;; 6]]] - 2 identity) + 17/100 pair[3, 4] + If[complexSDS, 29/100, -17/100] pair[5, 6];
  tunnel[amplitude_, firstBathSpin_] := Sum[
    amplitude create[[firstBathSpin + spin]].destroy[[1 + spin]] +
      Conjugate[amplitude] create[[1 + spin]].destroy[[firstBathSpin + spin]],
    {spin, 0, 1}];
  hamiltonian = dot + bath + If[complexSDS,
    tunnel[Sqrt[7/(100 Pi)] Exp[I Pi/6], 3] + tunnel[Sqrt[16/(100 Pi)], 5],
    Sqrt[2 (18/100)/Pi] (tunnel[Cos[Pi/12], 3] + tunnel[Sin[Pi/12], 5])];
  hamiltonian = N[Normal[hamiltonian]];
  ground = Min[Eigenvalues[hamiltonian]];
  check["physical ground-state energy", Abs[seed["ground"] - ground] < 2 10^-12];
  If[!complexSDS,
    alternative = Sort[Eigenvalues[hamiltonian + N[Normal[34/100 pair[5, 6]]]]];
    check["equal gaps in the SDS channels change the excitation energies",
      Max[Abs[(alternative - First[alternative]) - (Sort[Eigenvalues[hamiltonian]] - ground)]] > 10^-3]];
  sectors = seed["sectors"];
  check["complete SPSU2 spin sectors", Sort[sectors[[All, 1]]] == {{1}, {2}, {3}, {4}}];
  check["complex seed flag", seed["complex"] === complexSDS];
  projection = Table[Sum[BitGet[state, 2 site] - BitGet[state, 2 site + 1], {site, 0, 2}], {state, 0, 63}];
  Do[
    (* Each spin multiplet supplies one state at each allowed spin projection. *)
    block = Flatten[Position[projection, twiceSz, {1}]];
    expected = Eigenvalues[hamiltonian[[block, block]]] - ground;
    actual = Flatten[Cases[sectors, {{ss_}, e_} /; ss > twiceSz && EvenQ[ss - 1 - twiceSz] :> e]];
    checkEnergies[{"superconducting seed", "2 Sz" -> twiceSz}, actual, expected],
    {twiceSz, 0, 3}];
];

seed = readSeed["data"];
Switch[Environment["NRG_SEED_CASE"],
  "legacy_lrspin",
    (* Empty bath, Q=-2. Impurity exchange alone determines the parity. *)
    emptyBath = Select[seed["sectors"], First[First[#]] == -2 &];
    check["exchange-odd singlet and exchange-even triplet",
      Sort[emptyBath[[All, 1]]] == {{-2, -1, 1}, {-2, 1, -1}, {-2, 1, 1}, {-2, 3, 1}}];
    checkEnergies["singlet energy", Flatten[Cases[emptyBath, {{-2, 1, -1}, e_} :> e]], {0}];
    checkEnergies["triplet energy", Flatten[Cases[emptyBath, {{-2, _, 1}, e_} :> e]], {0.32, 0.32, 0.32}];
    check["absolute antiferromagnetic exchange energy", Abs[seed["ground"] + 3/4 0.32] < 2 10^-12],
  "legacy_hook_basis",
    dimensions[sectors_] := Sort[({#[[1]], Length[#[[2]]]} & /@ sectors)];
    check["unmodified seed dimensions", dimensions[readSeed["without-hook/data"]["sectors"]] ==
      {{{-1, 1}, 1}, {{0, 0}, 1}, {{0, 2}, 1}, {{1, 1}, 1}}];
    check["spectator spin tensor product dimensions", dimensions[seed["sectors"]] ==
      {{{-1, 0}, 1}, {{-1, 2}, 1}, {{0, -1}, 1}, {{0, 1}, 2}, {{0, 3}, 1}, {{1, 0}, 1}, {{1, 2}, 1}}],
  "legacy_manual_v_scalar",
    checkManualHybridization[seed, KroneckerProduct[{{23/100, 53/(100 Sqrt[Pi])}, {53/(100 Sqrt[Pi]), 17/100}}, IdentityMatrix[2]]],
  "legacy_manual_v_spin_mixing",
    (* The rows of V are bath spins, the columns are dot spins. *)
    coupling = {{51, 19}, {-31, 44}}/(100 Sqrt[Pi]);
    checkManualHybridization[seed, ArrayFlatten[{
      {9/100 IdentityMatrix[2], Transpose[coupling]},
      {coupling, DiagonalMatrix[{-21/100, 31/100}]}
    }]],
  "nrginit_complexsds", checkSuperconductingSeed[seed, True],
  "nrginit_sds", checkSuperconductingSeed[seed, False],
  _, Print["Unknown seed test"]; Exit[1]
];
Print["Seed checks passed for ", Environment["NRG_SEED_CASE"]];
Exit[0];
