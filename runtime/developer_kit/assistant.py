#!/usr/bin/env python3
"""Run a bounded research session with an operator-configured Python assistant."""

import argparse
import json
import os
from pathlib import Path
import sys
from uuid import uuid4

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import bridge
from integration.runtime import Budget, canonical, execute


def session(program, brief, rounds, seconds, out):
    if not program.is_file() or not 1 <= rounds <= 5 or not 0 < seconds <= 600:
        raise ValueError("Expected a local Python assistant, 1–5 rounds and a shared budget up to 600 seconds")
    if not 0 < len(brief.strip()) <= 10_000:
        raise ValueError("Research brief must contain up to 10,000 characters")
    root = out.resolve() / ("assistant-" + uuid4().hex)
    root.mkdir(parents=True, exist_ok=False)
    budget = Budget(seconds)
    feedback = None
    summaries = []
    capabilities = bridge.capabilities()
    for index in range(rounds):
        directory = root / f"round_{index + 1:02d}"
        directory.mkdir()
        result = {"round": index + 1, "state": "OPEN"}
        try:
            turn = budget.child(budget.left() / (rounds - index))
            packet = {"protocol": "drnas-assistant-1", "brief": brief, "round": index + 1,
                      "capabilities": capabilities, "previous_campaign": feedback}
            input_file = directory / "assistant_input.json"
            output_file = directory / "proposal.json"
            input_file.write_text(canonical(packet) + "\n")
            stage = execute(["@python", "-B", program], directory, turn.child(turn.left() / 3),
                            directory / "assistant.log", stdin=input_file, stdout=output_file)
            if stage["returncode"]:
                raise ValueError("Assistant exited unsuccessfully")
            with output_file.open("rb") as stream:
                raw = stream.read(bridge.MAX_INPUT_BYTES + 1)
            if len(raw) > bridge.MAX_INPUT_BYTES:
                raise ValueError("Assistant proposal exceeds 2 MB")
            proposal = bridge.strict_json(raw)
            bridge.validate(proposal)
            if proposal["action"] != "execute" or proposal["task"]["kind"] != "research_campaign":
                raise ValueError("Assistant must return an execute proposal for a research campaign")
            response = bridge.handle(proposal, directory / "runs", seconds=turn.left())
            feedback = response.get("campaign")
            result.update(state=response["job_state"], verdict=response["verdict"],
                          dossier=feedback, evidence_directory=response.get("local_work_directory"))
        except TimeoutError:
            result.update(state="OPEN", reason="ROUND_DEADLINE")
        except (ValueError, TypeError, KeyError, OSError, RecursionError) as error:
            result.update(state="REJECTED", reason=str(error))
        summaries.append(result)
        (directory / "summary.json").write_text(canonical(result) + "\n")
        if result["state"] == "REJECTED":
            break
        try:
            budget.left()
        except TimeoutError:
            break
    return {"work": str(root), "rounds": summaries, "remaining_rounds": rounds - len(summaries)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--program", type=Path, required=True)
    parser.add_argument("--brief", required=True)
    parser.add_argument("--rounds", type=int, default=2)
    parser.add_argument("--seconds", type=float, default=120)
    parser.add_argument("--out", type=Path, default=Path("runs"))
    args = parser.parse_args()
    result = session(args.program.resolve(), args.brief, args.rounds, args.seconds, args.out)
    print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
    return int(any(row["state"] == "REJECTED" for row in result["rounds"]))


if __name__ == "__main__":
    sys.exit(main())
