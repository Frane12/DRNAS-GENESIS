"""Generate a scoped, exact field-network research campaign for the Core.

All variables are integrated energies, not pointwise PDE fields. Transfers
include transport, pressure work and moving-partition terms where applicable.
No assumption of a constitutive relation or global PDE regularity is made.
"""
from itertools import combinations

PACKETS = 3  # two resolved regions plus the complement


def energy(i, t):
    return f"e{i}t{t}"


def source(i, t):
    return f"p{i}t{t}"


def dissipation(i, t):
    return f"d{i}t{t}"


def transfer(i, j, t):
    return f"q{i}{j}t{t}"


def row(a, sense="<="):
    return {"a": {k: v for k, v in a.items() if v}, "sense": sense, "b": 0}


def proposal(blocks=2):
    if type(blocks) is not int or blocks not in (2, 3):
        raise ValueError("Field network supports two or three time blocks.")
    ids = range(PACKETS)
    edges = list(combinations(ids, 2))
    times = range(1, blocks + 1)
    premises = [row({energy(i, t): -1}) for t in range(blocks + 1) for i in ids]
    for t in times:
        for i in ids:
            # Positive q_ij means transport from i to j. Positive p is
            # external work; negative work can be represented as a separate sink.
            a = {energy(i, t): 1, energy(i, t-1): -1,
                 source(i, t): -1, dissipation(i, t): 1}
            for j, k in edges:
                if i == j:
                    a[transfer(j, k, t)] = 1
                elif i == k:
                    a[transfer(j, k, t)] = -1
            premises.extend((row(a, "="), row({source(i, t): -1}),
                             row({dissipation(i, t): -1})))

    supplied = {energy(i, 0): -1 for i in ids}
    supplied.update({source(i, t): -1 for i in ids for t in times})
    total = {**supplied, **{energy(i, blocks): 1 for i in ids},
             **{dissipation(i, t): 1 for i in ids for t in times}}
    regional = {energy(0, blocks): 1, **supplied}
    # Net outward transfer from the complement {1,2} into region 0.
    net = {transfer(0, j, t): -1 for j in (1, 2) for t in times}
    net.update({energy(i, 0): -1 for i in (1, 2)})
    net.update({source(i, t): -1 for i in (1, 2) for t in times})
    # An individual directed flow can be unbounded even for fixed total energy.
    edge = {transfer(0, 1, 1): 1, **supplied}
    # A region with zero initial energy is not isolated by balances alone.
    excitation = {energy(1, 1): 1, energy(1, 0): -1, source(1, 1): -1}
    def node(name, a):
        return {"id": name, "after": {}, "conclusion": row(a)}
    obligations = [
        node("energy_balance_upper", total),
        node("energy_balance_lower", {k: -v for k, v in total.items()}),
        node("regional_energy", regional),
        node("net_cut_transfer", net),
        node("edge_transfer_cap", edge),
        node("local_excitation_cap", excitation),
        {"id": "pde_flux_closure", "after": {"edge_transfer_cap": "IMPLICATION_REFUTED"},
         "question": "Iz NS dinamike izvedi ogradu stvarnog prijenosa kroz granice paketa, uključujući tlak, geometriju i gibanje particije. Skalarni ciklički protuprimjer nije NS singularnost."},
        {"id": "excitation_geometry", "after": {"local_excitation_cap": "IMPLICATION_REFUTED"},
         "question": "Odredi dodatni lokalni uvjet pobude preko tenzora deformacije i vrtložnosti; provjeri Gaussovu bilancu i transport na istoj putanji."},
        {"id": "continuum_limit", "after": {"regional_energy": "IMPLICATION_PROVED",
                                             "net_cut_transfer": "IMPLICATION_PROVED"},
         "question": "Ogradi koncentraciju i kumulativni pozitivni prijenos uniformno pri profinjenju particije, vremenskih blokova i prostorne domene. Konačna energija sama nije dokaz regularnosti R3."},
    ]
    return {"schema_version": "1.0", "action": "execute",
            "user_message": "DRNAS teorija polja fluida: mreža energetskih paketa.",
            "summary": "Egzaktne implikacije i protuprimjeri modela bilance.",
            "assumptions": [
                "Tri regije čine potpunu particiju; treća uključuje pozadinu.",
                "Svi članovi su integrirane energije. Prijenos je potpisan i antisimetričan. Disipacija i vanjski dotok su nenegativni; negativni vanjski rad nije zasebno modeliran.",
                "Bilance su premise modela, ne dokaz da ih proizvoljna NS putanja ili particija ostvaruje.",
            ],
            "task": {"kind": "research_campaign",
                     "objective": "Razdvojiti mrežne zakone očuvanja od nedostajuće fizikalne veze prijenosa i pobude.",
                     "premises": premises, "obligations": obligations}}


def main():
    import argparse
    import json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--blocks", type=int, default=2, choices=(2, 3))
    args = parser.parse_args()
    print(json.dumps(proposal(args.blocks), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
