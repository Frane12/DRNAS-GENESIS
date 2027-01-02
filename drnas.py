#!/usr/bin/env python3
"""Run a DRNAS task through the installed runtime's structured bridge."""

import argparse
import json
import os
from pathlib import Path
import re
import sys


RUNTIME = Path(__file__).resolve().parent / "runtime"
PSD_REQUEST = re.compile(
    r"\s*provjeri\s+je\s+li\s+matrica\s+(\[.*\])\s+"
    r"pozitivno\s+semidefinitna\s*[.?]?\s*",
    re.IGNORECASE | re.DOTALL,
)
MAX_TEXT = 20_000
MAX_MATRIX_SIZE = 64


def json_proposal(message, bridge):
    if len(message.encode("utf-8")) > bridge.MAX_INPUT_BYTES:
        raise ValueError("Zadatak prelazi 2 MB.")
    if message.lstrip().startswith("{"):
        return bridge.strict_json(message)
    if len(message) > MAX_TEXT or not message.strip():
        raise ValueError("Tekst zadatka mora imati od 1 do 20.000 znakova.")

    match = PSD_REQUEST.fullmatch(message)
    if not match:
        return {
            "schema_version": bridge.VERSION,
            "action": "clarify",
            "user_message": message,
            "questions": ["Možeš li poslati strukturirani JSON prema shemi DRNAS zadatka?"],
        }

    rows = bridge.strict_json(match.group(1))
    n = len(rows)
    if not 1 <= n <= MAX_MATRIX_SIZE or any(
        not isinstance(row, list) or len(row) != n or any(type(x) is not int for x in row)
        for row in rows
    ):
        raise ValueError("Unesi kvadratnu matricu cijelih brojeva reda od 1 do 64.")
    if any(rows[i][j] != rows[j][i] for i in range(n) for j in range(i)):
        raise ValueError("Za ovu provjeru matrica mora biti simetrična.")

    source = f"p op psd {n}\n" + "".join(" ".join(map(str, row)) + "\n" for row in rows)
    return {
        "schema_version": bridge.VERSION,
        "action": "execute",
        "user_message": message,
        "summary": "Provjera pozitivne semidefinitnosti matrice.",
        "assumptions": ["Matrica je realna i simetrična."],
        "task": {"kind": "core", "source_text": source},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--file", type=Path, help="Putanja do JSON zadatka")
    parser.add_argument("--capabilities", action="store_true")
    parser.add_argument("--freedom", action="store_true", help="Typed symbolic research through central controller")
    parser.add_argument("--discover", action="store_true", help="ASTRO-12 typed symbolic discovery")
    parser.add_argument("--eih", action="store_true", help="ASTRO-11.2 operator composition")
    parser.add_argument("--relativity", action="store_true", help="ASTRO-11 leading solar 1PN correction")
    parser.add_argument("--yarkovsky", action="store_true", help="ASTRO-10 transverse acceleration sensitivity")
    parser.add_argument("--tide", action="store_true", help="ASTRO-09 tidal loading and planar rotation")
    parser.add_argument("--chaos", action="store_true", help="ASTRO-08 finite-time orbital sensitivity")
    parser.add_argument("--defense", action="store_true", help="ASTRO-07 hypothetical planetary defense")
    parser.add_argument("--atlas", action="store_true", help="ASTRO-06 2D sensitivity atlas")
    parser.add_argument("--keyhole", action="store_true", help="ASTRO-05 bounded N-body sensitivity scan")
    parser.add_argument("--solar", action="store_true", help="ASTRO-02 JPL N-body research")
    parser.add_argument("--astro", action="store_true", help="ASTRO-01 bounded orbital resonance research")
    parser.add_argument("--math", type=Path, help="DRNAS-MATH JSON task")
    parser.add_argument("--lyap", choices=["all","LYAP01","LYAP02","LYAP03","LYAP04","LYAP05","LYAP06"], help="Research-only LYAP regression replay")
    parser.add_argument("--ns-research", choices=["autonomous", "quick", "full", "discovery", "simultaneous", "handover", "jojo-miller", "concentration", "concentration-audit", "regeneration", "regeneration-audit"],
                        help="DRNAS NS 2.4, sinteza i provjera hipoteza na novim 3D poljima")
    parser.add_argument("--ns-next", action="store_true", help="Istraži sljedeći otvoreni mehanizam uz simultaneous")
    parser.add_argument("--ns-prior", type=Path, help="Prethodni istraživački zapis ORCH25, samo za čitanje")
    parser.add_argument("--fluid-transfer", metavar="STUDY",
                        help="Provjera prijenosa energije (all, phase, density, turn, symmetry, shear)")
    parser.add_argument("--fluid-forecast", type=Path,
                        help="JSON prognoza gustoće ili smicanja za zadane obitelji")
    parser.add_argument("--out", type=Path, default=Path("runs"))
    parser.add_argument("--memory", type=Path)
    parser.add_argument("--seconds", type=float)
    parser.add_argument("zadatak", nargs="?")
    args = parser.parse_args()
    if args.seconds is None:
        args.seconds = 900 if args.ns_research else 60
    if args.ns_next and args.ns_research != "simultaneous":
        parser.error("--ns-next se koristi samo uz --ns-research simultaneous.")
    if args.ns_prior is not None and not args.ns_research:
        parser.error("--ns-prior se koristi samo uz --ns-research.")
    if sum((args.ns_research is not None, args.file is not None, args.fluid_transfer is not None, args.fluid_forecast is not None, args.capabilities, args.zadatak is not None, args.lyap is not None, args.math is not None, args.astro, args.solar, args.keyhole, args.atlas, args.defense, args.chaos, args.tide, args.yarkovsky, args.relativity, args.eih, args.discover, args.freedom)) != 1:
        parser.error("Zadaj jedan tekstualni zadatak, --file, --math, --lyap, --ns-research, --fluid-transfer, --fluid-forecast ili --capabilities.")
    if args.ns_research:
        if args.memory is not None:
            parser.error("DRNAS NS ne koristi dokaznu memoriju.")
        from research.navier_stokes.teorija_polja.ns_research import runner as ns
        result = ns.run(args.ns_research, args.out, args.seconds, args.ns_prior, args.ns_next)
        print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
        return int(result["job_state"] != "COMPLETED")
    if args.fluid_transfer is not None or args.fluid_forecast is not None:
        if args.memory is not None:
            parser.error("Istraživački pokusi prijenosa ne koriste dokaznu memoriju.")
        from research.navier_stokes.teorija_polja.transfer import runner as transfer
        result = transfer.run(args.fluid_transfer, args.fluid_forecast, args.out, args.seconds)
        print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
        return int(result["job_state"] != "COMPLETED")
    if args.discover or (args.zadatak is not None and args.zadatak.strip().lower() in {"astro-12","discover"}):
        return astro_entry({}, args.out, args.seconds, discover=True)
    if args.eih or (args.zadatak is not None and args.zadatak.strip().lower() in {"astro-11.2","eih"}):
        return astro_entry({}, args.out, args.seconds, eih=True)
    if args.relativity or (args.zadatak is not None and args.zadatak.strip().lower() in {"astro-11","relativity"}):
        return astro_entry({}, args.out, args.seconds, relativity=True)
    if args.yarkovsky or (args.zadatak is not None and args.zadatak.strip().lower() in {"astro-10","yarkovsky"}):
        return astro_entry({}, args.out, args.seconds, yarkovsky=True)
    if args.tide or (args.zadatak is not None and args.zadatak.strip().lower() in {"astro-09","tide"}):
        return astro_entry({}, args.out, args.seconds, tide=True)
    if args.chaos or (args.zadatak is not None and args.zadatak.strip().lower() in {"astro-08","chaos"}):
        return astro_entry({}, args.out, args.seconds, chaos=True)
    if args.defense or (args.zadatak is not None and args.zadatak.strip().lower() in {"astro-07","defense"}):
        return astro_entry({}, args.out, args.seconds, defense=True)
    if args.atlas or (args.zadatak is not None and args.zadatak.strip().lower() in {"astro-06","atlas"}):
        return astro_entry({}, args.out, args.seconds, atlas=True)
    if args.keyhole or (args.zadatak is not None and args.zadatak.strip().lower() in {"astro-05","keyhole"}):
        return astro_entry({}, args.out, args.seconds, keyhole=True)
    if args.solar or (args.zadatak is not None and args.zadatak.strip().lower() in {"astro-02", "sunčev sustav", "solar"}):
        return astro_entry({}, args.out, args.seconds, solar=True)
    if args.astro or (args.zadatak is not None and args.zadatak.strip().lower() in {"astro-01", "apophis", "simuliraj apophis"}):
        return astro_entry({}, args.out, args.seconds)
    if args.lyap is not None:
        from research.navier_stokes.lyap_suite.runner import run
        try:
            result = run(args.lyap,args.out,args.seconds)
        except (ValueError,OSError) as error:
            result = {"job_state":"REJECTED","verdict":"NOT_RUN","claims":[],"error":str(error)}
        print(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))
        return int(result["job_state"] != "COMPLETED")
    if not (RUNTIME / "developer_kit" / "bridge.py").is_file():
        parser.error("Nedostaje instalirani runtime/developer_kit/bridge.py.")

    # Keep the checksummed installation intact, including the shipped bytecode.
    sys.dont_write_bytecode = True
    os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
    sys.path.insert(0, str(RUNTIME / "developer_kit"))
    import bridge

    try:
        if args.capabilities:
            result = bridge.capabilities()
            from research.navier_stokes.teorija_polja.ns_research import runner as ns
            result["ns_research"] = ns.CAPABILITY
            if (RUNTIME.parent / "research/navier_stokes/teorija_polja/transfer/runner.py").is_file():
                from research.navier_stokes.teorija_polja.transfer import runner as transfer
                result["fluid_transfer"] = transfer.CAPABILITY
            result["lyap_research_replay"] = {"command":"--lyap","modules":["LYAP01","LYAP02","LYAP03","LYAP04","LYAP05","LYAP06"],"verdict":"RESEARCH_ONLY"}
            result["discovery"] = {"command":"--discover","kind":"discover","module":"ASTRO-12","verdict":"RESEARCH_ONLY"}
            result["eih"] = {"command":"--eih","kind":"eih","module":"ASTRO-11.2","verdict":"RESEARCH_ONLY"}
            result["relativity"] = {"command":"--relativity","kind":"relativity","module":"ASTRO-11","verdict":"RESEARCH_ONLY"}
            result["yarkovsky"] = {"command":"--yarkovsky","kind":"yarkovsky","module":"ASTRO-10","verdict":"RESEARCH_ONLY"}
            result["tide"] = {"command":"--tide","kind":"tide","module":"ASTRO-09","verdict":"RESEARCH_ONLY"}
            result["chaos"] = {"command":"--chaos","kind":"chaos","module":"ASTRO-08","verdict":"RESEARCH_ONLY"}
            result["defense"] = {"command":"--defense","kind":"defense","module":"ASTRO-07","verdict":"RESEARCH_ONLY"}
            result["atlas"] = {"command":"--atlas","kind":"atlas","module":"ASTRO-06","verdict":"RESEARCH_ONLY"}
            result["keyhole"] = {"command":"--keyhole","kind":"keyhole","module":"ASTRO-05","verdict":"RESEARCH_ONLY"}
            result["solar"] = {"command":"--solar","kind":"solar","module":"ASTRO-02","verdict":"RESEARCH_ONLY"}
            result["astro"] = {"command":"--astro","kind":"astro","module":"ASTRO-01","verdict":"RESEARCH_ONLY"}
            result["drnas_math"] = {"version":"0.7","command":"--math","routes":["invariant","matrix_psd","matrix_pd",*bridge.MATH_ENGINES]}
        elif args.freedom or (args.zadatak is not None and args.zadatak.strip().lower() in {"freedom","mathphy-freedom","astro-12.1"}):
            result = bridge.handle(proposal_for({"kind":"symbolic_research","task":{}}),args.out,args.memory,args.seconds)
        elif args.math is not None:
            from research.navier_stokes.lyap_suite.math02.math03 import run
            with args.math.open("rb") as stream:
                content = stream.read(bridge.MAX_INPUT_BYTES + 1)
            if len(content) > bridge.MAX_INPUT_BYTES:
                raise ValueError("Zadatak prelazi 2 MB.")
            task = bridge.strict_json(content)
            routes = bridge.MATH_ENGINES
            if isinstance(task,dict) and isinstance(task.get("op"),str) and task["op"] in routes:
                result = bridge.handle(proposal_for({"kind":"math","task":task}),args.out,args.memory,args.seconds)
            else:
                result = run(task,bridge,args.out,args.memory,args.seconds)
        else:
            if args.file is None:
                proposal = json_proposal(args.zadatak, bridge)
            else:
                with args.file.open("rb") as stream:
                    content = stream.read(bridge.MAX_INPUT_BYTES + 1)
                if len(content) > bridge.MAX_INPUT_BYTES:
                    raise ValueError("Zadatak prelazi 2 MB.")
                proposal = bridge.strict_json(content)
            if isinstance(proposal, dict) and proposal.get("action") == "execute" and isinstance(proposal.get("task"), dict) and proposal["task"].get("kind") in {"astro", "solar", "keyhole", "atlas", "defense", "chaos", "tide", "yarkovsky", "relativity", "eih", "discover"}:
                task = proposal["task"]
                if set(task) - {"kind", "parameters"} or proposal.get("schema_version") != "1.0":
                    raise ValueError("Invalid ASTRO-01 proposal")
                return astro_entry(task.get("parameters", {}), args.out, args.seconds, solar=task["kind"]=="solar", keyhole=task["kind"]=="keyhole", atlas=task["kind"]=="atlas", defense=task["kind"]=="defense", chaos=task["kind"]=="chaos", tide=task["kind"]=="tide", yarkovsky=task["kind"]=="yarkovsky", relativity=task["kind"]=="relativity", eih=task["kind"]=="eih", discover=task["kind"]=="discover")
            result = bridge.handle(proposal, args.out, args.memory, args.seconds)
    except (ValueError, TypeError, KeyError, OSError, RecursionError) as error:
        result = {"job_state": "REJECTED", "verdict": "NOT_RUN", "claims": [], "error": str(error)}

    print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
    return int(result.get("job_state") in {"REJECTED", "FAILED", "TIMED_OUT"})


def astro_entry(task, out, seconds, solar=False, keyhole=False, atlas=False, defense=False, chaos=False, tide=False, yarkovsky=False, relativity=False, eih=False, discover=False):
    import subprocess
    if discover:
        from research.astro.discovery import run
    elif eih:
        from research.astro.eih import run
    elif relativity:
        from research.astro.relativity import run
    elif yarkovsky:
        from research.astro.yarkovsky import run
    elif tide:
        from research.astro.tide import run
    elif chaos:
        from research.astro.chaos import run
    elif defense:
        from research.astro.defense import run
    elif atlas:
        from research.astro.atlas import run
    elif keyhole:
        from research.astro.keyhole import run
    elif solar:
        from research.astro.solar import run
    else:
        from research.astro.runner import run
    try:
        result = run(task, out, seconds)
    except (ValueError, OSError, KeyError, IndexError, RuntimeError, subprocess.SubprocessError) as error:
        result = {"job_state":"FAILED","verdict":"NOT_RUN","claims":[],"error":str(error)}
    print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
    return int(result["job_state"] != "COMPLETED")


def proposal_for(task):
    return {"schema_version":"1.0","action":"execute","user_message":"DRNAS " + task["kind"],
            "summary":"Izvršavanje formaliziranog DRNAS zadatka.","assumptions":[],"task":task}


if __name__ == "__main__":
    sys.exit(main())
