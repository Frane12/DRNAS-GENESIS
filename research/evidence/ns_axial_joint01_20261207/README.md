# Joint axial research replay

The archive holds the 11 worker outputs, ledger and communications, original scheduling CNFs and certificates, the separate Z-COLLAPSE01 model and refutation, and the proof-chain regression summary. Code revision 8912761f310e495f14f0ecf18234ba4e61849db2. Archive SHA-256 f786c039e31a37dbb724d840eae6bbb214a1afbd0a0a2f48e81294eda38aafbf.

From the repository root on Linux, with the native verifier available:

```sh
d=$(mktemp -d)
tar -xJf research/evidence/ns_axial_joint01_20261207/replay.tar.xz -C "$d"
python research/challenges/ns_sat_orchestrator.py collect --inputs "$d/routes" --out "$d/replayed.json"
cmp "$d/replayed.json" "$d/axial-handoff.json"
z="$d/routes/R3-Z-COLLAPSE01/worker-evidence/z-collapse01"
python runtime/core/verify.py "$z/growth.cnf" "$d/z-native/growth.cert" 10 --seconds 120
python runtime/core/verify.py "$z/capped.cnf" "$d/z-native/capped.cert" 20 --seconds 120
```

Scheduling decisions and algebraic controls have finite scope. The trajectory-wide continuation obligation in #291 remains open.
