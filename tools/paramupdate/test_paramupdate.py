"""Tests of paramupdate.

Usage: test_paramupdate.py text SOURCE_DIR WORK_DIR
       test_paramupdate.py programs SOURCE_DIR WORK_DIR NRGINIT NRG NRGCHAIN

text compares the updated files and the messages. programs checks that the rules of paramupdate are those of nrginit++, nrg
and nrgchain: they refuse the original files and accept the updated ones.
"""

from pathlib import Path
import re
import runpy
import shutil
import subprocess
import sys

MODE, SOURCE, WORK = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
TOOL = SOURCE / "tools/paramupdate/paramupdate"


def run(program, *arguments, directory=WORK):
    return subprocess.run([str(program), *arguments], cwd=directory, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)


def update(text, *options, status=0):
    """Update a param file with this text. Returns the new text and the messages."""
    path = WORK / "param"
    for old in WORK.glob("param*"):
        old.unlink()
    path.write_bytes(text.encode())
    process = run(sys.executable, TOOL, *options)
    assert process.returncode == status, (text, process.returncode, process.stdout)
    return path.read_bytes().decode(), process.stdout


def expect(messages, *texts):
    for text in texts:
        assert text in messages, (text, messages)


# A file that needs no change
COMPLETE = """[extra]
U=0.5
Gamma=0.05
delta=0

[param]
symtype=QS
model=SIAM
Lambda=2
Nmax=6
keep=200
"""


def moved_parameters():
    # Only the four parameters move, with their comments. The spelling of the other lines does not change.
    old = """# Kondo effect
[param]
symtype=QS
# Anderson model
U = 0.5
# hybridization
Gamma=0.05
delta=0

# chain
  Lambda=2
Nmax=6

# hopping and model
t=0.1
model=SIDE
keep=200
[sweep]
U=1,2
"""
    new = """# Kondo effect
[extra]
# Anderson model
U = 0.5
# hybridization
Gamma=0.05
delta=0
t=0.1

[param]
symtype=QS

# chain
  Lambda=2
Nmax=6

# hopping and model
model=SIDE
keep=200
[sweep]
U=1,2
"""
    text, messages = update(old)
    assert text == new, text
    expect(messages, "moved to [extra]: U=0.5, Gamma=0.05, delta=0, t=0.1", "param.orig")
    assert (WORK / "param.orig").read_text() == old
    # The second run finds nothing, and does not write a backup.
    process = run(sys.executable, TOOL)
    assert process.returncode == 0 and "nothing to change" in process.stdout, process.stdout
    assert not (WORK / "param.orig1").exists()

    # An existing section [extra] can also be the last one, without a final newline.
    text, _ = update("[param]\nU=0.5\nGamma=0.05\ndelta=0\nsymtype=QS\nmodel=SIAM\nvariant=MAGFIELD\nkeep=200\n\n[extra]\nB=0.1")
    assert text == "[param]\nsymtype=QS\nmodel=SIAM\nvariant=MAGFIELD\nkeep=200\n\n[extra]\nB=0.1\nU=0.5\nGamma=0.05\ndelta=0", text

    # The value in [extra] had precedence.
    text, messages = update(COMPLETE + "U=0.7\n")
    assert text == COMPLETE, text
    expect(messages, "removed U=0.7 from [param]: U=0.5 in [extra] was in use")


def files():
    assert update(COMPLETE)[1] == "param: nothing to change\n"
    # --dry-run
    old = COMPLETE + "restart=true\n"
    text, messages = update(old, "-n", status=1)
    assert text == old and not (WORK / "param.orig").exists()
    expect(messages, "not changed", "removed restart")
    # An earlier backup is kept.
    (WORK / "backup").mkdir()
    path = WORK / "backup" / "param.old"
    path.write_text(old)
    path.with_name("param.old.orig").write_text("first")
    process = run(sys.executable, TOOL, path, WORK / "missing")
    assert process.returncode == 2 and "missing" in process.stdout, process.stdout
    assert path.read_text() == COMPLETE
    assert path.with_name("param.old.orig").read_text() == "first" and path.with_name("param.old.orig1").read_text() == old
    # Text that is not UTF-8, Windows line endings and blanks in a header
    path.write_bytes(b"# \xe9\r\n" + COMPLETE.replace("[param]", "[param] ").replace("\n", "\r\n").encode())
    assert run(sys.executable, TOOL, path).returncode == 0
    assert path.read_bytes() == b"# \xe9\n" + COMPLETE.encode()
    # Files that the programs would refuse too are not changed.
    for text, message in ((COMPLETE + "keep=100\n", "keep is given twice"), (COMPLETE + "[param]\nT=1\n", "[param] is given twice"),
                          ("U=1\n", "no section [param]")):
        new, messages = update(text, status=2)
        assert new == text
        expect(messages, message)


def findings():
    """Settings that are missing, have been removed or have no effect"""
    extra, param = COMPLETE.split("\n\n")
    for settings, message in (
            ("shift0=0", "shift0 has been removed"), ("nrxi=20", "nrxi has been removed"), ("band=adapt", "band=adapt has been removed"),
            ("options=TEMPLATE", "options=TEMPLATE has been removed"), ("tri=nambu", "tri=nambu has been removed"),
            ("dos=Delta.dat", "dos is set, but not band"), ("specd=A_d-A_d", "specd requires an algorithm"),
            ("accumulation=0.1", "accumulation requires linstep"), ("absolute=true", "data_has_rescaled_energies=false"),
            ("floquet=true\nT=1\nfdmexpv=true", "floquet=true does not support fdmexpv"), ("tri=none\nchain_file=c", "Remove Gamma")):
        text, messages = update(COMPLETE + settings + "\n", "--reproduce", status=1)
        assert text == COMPLETE + settings + "\n", text
        expect(messages, "ERROR", message)
    for settings, message in (
            ("symtype=QSZ\nT=1\nfdm=true\nbroaden=false\nspecd=A_d-A_d", "specd=A_d-A_d-u A_d-A_d-d"), ("symtype=QSC3", "symtype=QSC3 has been removed")):
        expect(update(COMPLETE.replace("symtype=QS", settings), status=1)[1], message)
    sds = COMPLETE.replace("symtype=QS", "symtype=SPSU2\nvariant=SDS\nbcsgap=0.1").replace("model=SIAM", "model=ONE")
    expect(update(sds, status=1)[1], "bcsgap1 and bcsgap2 with opposite signs")

    # Defaults that changed. Without --reproduce the file does not change.
    for settings, message, added in (
            ("", "keep and keepenergy are not set", "keep=100"), ("keepenergy=8\n", "now 10000, earlier 100", "keep=100"),
            ("keep=200\nT=1\nfdm=true\nspecd=A_d-A_d\n", "extend to T/10", "broaden_min_ratio=3"),
            ("keep=200\nT=1\nfdm=true\nspecd=A_d-A_d\nbroaden_min=1e-3\nbandrescale=2\n", "extend to 10*bandrescale", "broaden_max=10"),
            ("keep=200\nband=asymode\n", "uses the integral method", "f_method=ode")):
        old = COMPLETE.replace("keep=200\n", settings)
        text, messages = update(old)
        assert text == old
        expect(messages, "warning", message)
        assert update(old, "--reproduce")[0] == old + added + "\n"
    for settings in ("tri=manual\nbandrescale=2", "discretization=Y\nvariant=SW"):
        assert update(COMPLETE + settings + "\n", "--reproduce")[0] == COMPLETE + settings + "\n"

    # Neither a sweep variable nor an expression is a number.
    sweep = COMPLETE.replace("U=0.5", "U=$U").replace("keep=200", "keep=$k") + "T=$T\nTmin_ratio=0.1\naccumulation=$a\nbandrescale=$D\n"
    text, messages = update("#AUTOLOOP: nrginit++ && nrg\n@$U=0.1; $U<1; $U+=0.1\n" + sweep, status=1)
    expect(messages, "Nmax=6 and Tmin_ratio exclude each other")

    # Files of adapt and nrgchain, of mixchain, and of the symplectic models
    assert update("[param]\nLambda=2\nNmax=20\ndos=Delta.dat\n", "--reproduce")[0].startswith("[param]\nLambda=2\nNmax=20\ndos=Delta.dat\nband=asymode\n")
    assert "nothing" in update("[param]\nLambda=2\nNmax=20\nchannels=2\n")[1]
    assert "nothing" in update("[param]\nLambda=2\nNmax=20\nband=adapt\n")[1]
    assert "nothing" in update("[extra]\nJ=0.1\n\n[param]\nsymtype=SP2K\nLambda=2\nNmax=20\nkeep=200\n")[1]


def local_models():
    template = "[param]\nsymtype=QS\nmodel=model.m\nNmax=6\nkeep=200\n"
    for model, missing in (("def1ch[1]; H = H0 + H1 + Hc;", "U, Gamma, delta"), ("def1ch[1]; H = H0 + eps number[d[]] + Hc;", "Gamma"),
                           ("(* U *) def1ch[1]; H1 = eps number[d[]]; H = H0 + H1 + gammaPolCh[1] hop[f[0], d[]];", "Gamma"),
                           ("def1ch[1]; H1 = H1 + B spinz[d[]]; H = H0 + H1 + Hc;", "U, Gamma, delta"),
                           ("def1ch[2]; H = H0 + t hop[d[], a[]] + U hubbard[d[]];", "U, t"), ("def1ch[0]; t = 1; H = H0 + J x;", "")):
        (WORK / "model.m").write_text(model)
        text, messages = update(template)
        assert text == template
        if missing:
            expect(messages, f"warning: not set in [extra]: {missing}. The initializers stop if model=model.m uses them")
        else:
            expect(messages, "nothing to change")
    (WORK / "model.m").unlink()
    expect(update(template)[1], "not set in [extra]: U, Gamma, delta, t.")
    # A variant that only nrginit has
    expect(update(template.replace("model.m", "SIAM\nvariant=FM"))[1], "warning: not set in [extra]: U, Gamma, delta. ")


def readme():
    blocks = re.findall(r"```(ini|text)\n(.*?)```", (TOOL.parent / "README.md").read_text(), re.DOTALL)
    (_, old), (_, new), (_, expected) = blocks
    text, messages = update(old, status=1)
    assert messages == expected, messages
    assert text.startswith(new.replace("...\n", "")), text


def symmetry_types(tool):
    names, resolved, polarized, pairing = set(), set(), set(), set()
    for match in re.finditer(r"^NRG_SYMMETRY\((.*)\)", (SOURCE / "c++/symmetries.def").read_text(), re.MULTILINE):
        fields = [field.strip() for field in match[1].split(",")]
        names.add(fields[0])
        for column, types in ((3, resolved), (10, polarized), (11, pairing)):
            if fields[column] == "true":
                types.add(fields[0])
    assert len(names) > 30
    assert (resolved, polarized, pairing) == (tool["SPIN_RESOLVED"], tool["POLARIZED"], tool["PAIRING"])


def built_in_models(tool, nrginit):
    """Each parameter in the table is required, and none is missing."""
    others = {"eps": 0.1, "B": 0, "Bx": 0, "By": 0, "Bz": 0, "Borb": 0, "phi": 0, "V": 0.1, "eps1": 0.1, "eps2": 0.1, "eps3": 0.1,
              "anodelta": 0, "majdeltaup": 0, "majdeltado": 0, "spin": 1, "spin1": 1, "spin2": 1, "anD": 0, "anE": 0, "g1": 1, "g2": 1,
              "J12": 0.1, "Jkondo": 0.1, "Jkondo1": 0.1, "Jkondo2": 0.1, "Jkondo3": 0.1, "Jkondo1ch2": 0.1, "Jkondo2ch2": 0.1,
              **{f"an{i}{axis}": 0 for i in (1, 2) for axis in "xyz"}}
    symtypes = {("SIAM", "MAGFIELDXYZ"): "U1", ("SIAM", "MAJORANAUPDO"): "P", ("SIAM", "MAGFIELD"): "QSZ", ("SIAM", "MAGFIELDEPS"): "QSZ",
                ("ONE", "SIAMFIELD"): "QSZ", ("ONE", "SDS"): "SPSU2\nbcsgap=0", ("SIDE", "MAGFIELD"): "QSZ", ("SL3", ""): "SL3",
                ("KONDO", "FIELDXYZ"): "U1", ("KONDO", "ANISONEW"): "QSZ", ("KONDO2CH", "ANISONEW"): "QSZ", ("KONDO2CH", ""): "QSZ", ("KONDO", ""): "QSZ",
                ("ONEKONDO2CH", "FULLBY"): "U1", ("ONEKONDO2CH", "FULL"): "U1", ("TWOKONDO2CH", "FULL"): "U1", ("TWOKONDO", ""): "QSZ"}
    for model, variants in tool["MODELS"].items():
        for variant, needed in variants.items():
            settings = f"[param]\nsymtype={symtypes.get((model, variant), 'QS')}\nmodel={model}\nvariant={variant}\nLambda=2\nNmax=2\nkeep=100\n"
            for omitted in (None, *needed):
                extra = {**others, **{key: 0.1 for key in needed if key != omitted}}
                (WORK / "param").write_text("[extra]\n" + "".join(f"{key}={value}\n" for key, value in extra.items()) + settings)
                process = run(nrginit)
                assert (process.returncode == 0) == (omitted is None), (model, variant, omitted, process.stdout)
                if omitted:
                    assert re.search(rf"\b{omitted}\b", process.stdout), (omitted, process.stdout)


def programs(nrginit, nrg, nrgchain):
    tool = runpy.run_path(str(TOOL))
    built_in_models(tool, nrginit)

    fdm = "T=0.01\nfdm=true\nops=A_d n_d\nspecd=A_d-A_d\n"
    qsz = COMPLETE.replace("symtype=QS", "symtype=QSZ")
    cases = [  # an old file and the message of nrginit++, which also makes the checks of nrg
        (COMPLETE.replace("[extra]\n", "").replace("\n\n[param]", "").replace("U=", "[param]\nU=", 1), "must be in [extra], not in [param]"),
        (COMPLETE + "U=0.7\n", "must be in [extra], not in [param]"),
        (COMPLETE.replace("model=SIAM\n", ""), "model is not set"),
        (COMPLETE.replace("delta=0\n", ""), "Unresolved symbol delta"),
        (COMPLETE.replace("Gamma=0.05\n", "") + "band=dmft\ndiscretization=Y\n[dmft]\ngamma=0.1\n", "band=dmft requires Gamma"),
        (COMPLETE.replace("symtype=QS", "symtype=SPSU2"), "symtype=SPSU2 requires bcsgap"),
        (qsz + "polarized=true\nband=flat_with_bulk_field\n", "requires bulkh"),
        (COMPLETE + "band=flat\ndos=Delta.dat\n", "dos has no effect"),
        (COMPLETE + "bcsgap=0.1\n", "bcsgap has no effect"),
        (qsz + "globalB=0.1\n", "globalB has no effect"),
        (qsz + "polarized=true\nglobalh=0.1\n", "globalh has no effect"),
        (COMPLETE + "bulkh=0.1\n", "bulkh has no effect"),
        (COMPLETE + "T=0.1\nTmin_ratio=1\n", "Specify either Nmax or Tmin_ratio"),
        (COMPLETE.replace("[param]", "[param] "), "section header"),
        (COMPLETE + fdm.replace("T=0.01\n", ""), "fdm=true requires the temperature"),
        (COMPLETE + "Tmin_ratio=1\n" + fdm.replace("T=0.01\n", ""), "fdm=true requires the temperature"),
    ]
    for old, message in cases:
        for name in ("data", "td", "param", "DONE"):
            (WORK / name).unlink(missing_ok=True)
        (WORK / "param").write_text(old)
        process = run(nrginit)
        assert process.returncode != 0 and message in process.stdout, (old, message, process.stdout)
        text, _ = update(old, "--reproduce")
        for program in (nrginit, nrg):
            process = run(program)
            assert process.returncode == 0, (text, process.stdout)
        assert (WORK / "td").exists()

    # Nothing in the file tells the intention: paramupdate reports an error.
    for settings, message in (("specd=A_d-A_d\nops=A_d\n", "require an algorithm"), ("accumulation=0.1\n", "requires linstep"),
                              ("absolute=true\n", "requires data_has_rescaled_energies=false")):
        update(COMPLETE + settings, "--reproduce", status=1)
        process = run(nrginit)
        assert process.returncode != 0 and message in process.stdout, (settings, process.stdout)
    update(qsz + fdm, "--reproduce", status=1)
    assert run(nrginit).returncode == 0
    process = run(nrg)
    assert process.returncode != 0 and "-u" in process.stdout, process.stdout

    # nrgchain with the analytic discretization of a constant function
    (WORK / "Delta.dat").write_text("-1 0.1\n1 0.1\n")
    old = "[param]\nLambda=2\nNmax=10\nhardgap=true\nadapt=false\n"
    (WORK / "param").write_text(old)
    process = run(nrgchain, "param")
    assert process.returncode != 0 and "requires boundary" in process.stdout, process.stdout
    (WORK / "param").write_text(old.replace("hardgap=true\n", ""))
    process = run(nrgchain, "param")
    assert process.returncode != 0 and "band is not set" in process.stdout, process.stdout
    text, _ = update(old, "--reproduce")
    assert "band=asymode\n" in text and "boundary=0\n" in text, text


if __name__ == "__main__":
    shutil.rmtree(WORK, ignore_errors=True)
    WORK.mkdir(parents=True)
    if MODE == "programs":
        programs(*sys.argv[4:])
    else:
        moved_parameters()
        files()
        findings()
        local_models()
        readme()
        symmetry_types(runpy.run_path(str(TOOL)))
