#!/usr/bin/env bash
# Build the side-by-side 1.9.0 research variant using the published 1.8.0 binary as input.
set -euo pipefail
cd "$(dirname "$0")"
: "${TOOLS:?directory with Android build-tools 35, android.jar, apktool.jar, ecj.jar}"
: "${KEYSTORE:?path to your own signing keystore}" "${STOREPASS:?set STOREPASS in environment}"
BT="$TOOLS/android-15"
PLATFORM="$TOOLS/android-35/android.jar"
OUT=${OUT:-"$PWD/DRNAS-Fluid-1.9.0.apk"}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
hash() { printf '%s  %s\n' "$1" "$2" | sha256sum -c -; }
hash 56d59c524fc764263ba8d345754d8daf55b1887818b15cd3b594f555d249e2db "$TOOLS/apktool.jar"
hash 97c566b120009c203a2fc8b291f4a9adbc171cf1ccb70f06f6b4e1828c00ce8e "$TOOLS/ecj.jar"
if [[ -z "${BASE_APK:-}" ]];then
    BASE_APK="$tmp/base.apk"
    curl -fsSL "https://github.com/Frane12/DRNAS-GENESIS/releases/download/drnas-fluid-v1.8.0/DRNAS-Fluid-1.8.0.apk" -o "$BASE_APK"
fi
hash 76529e684a7ce9cbfff68b34c377678132bf61a3f07554557923ca08174050a2 "$BASE_APK"
"$BT/apksigner" verify "$BASE_APK"
mkdir "$tmp/obj" "$tmp/dex"
java -jar "$TOOLS/ecj.jar" -1.8 -proc:none -classpath "$PLATFORM" -d "$tmp/obj" app/*.java
"$BT/d8" --min-api 29 --lib "$PLATFORM" --output "$tmp/dex" "$tmp"/obj/hr/drnas/regen/*.class
java -jar "$TOOLS/apktool.jar" d "$BASE_APK" -o "$tmp/app"
python3 - "$tmp/app" <<'PY'
from pathlib import Path
import sys
root=Path(sys.argv[1])
def change(path, old, new, count=1):
    p=root/path
    s=p.read_text()
    if s.count(old)!=count: raise ValueError((p,old))
    p.write_text(s.replace(old,new))
change("AndroidManifest.xml","hr.drnas.fluid.transitions","hr.drnas.fluid.diagnostics",2)
change("AndroidManifest.xml","1.8.0","1.9.0")
change("AndroidManifest.xml","</application>",'<activity android:name="hr.drnas.regen.Dashboard" android:exported="false" android:configChanges="orientation|screenSize|smallestScreenSize|keyboardHidden|uiMode"/></application>')
change("apktool.yml","versionCode: 11","versionCode: 12")
change("apktool.yml","versionName: 1.8.0","versionName: 1.9.0")
for name in ("Logs","Lab"):
    src=f"smali/hr/drnas/fluid/{name}.smali"
    change(src,"hr.drnas.fluid.transitions.logs","hr.drnas.fluid.diagnostics.logs",2 if name=="Logs" else 1)
change(src,"1.8.0","1.9.0",2)
title='const-string v1, "REGULARITY LAB    /    3D"'
p=root/src
s=p.read_text()
j=s.index("    .line 103",s.index(title))
if "Lab;->add(Landroid/widget/LinearLayout;Landroid/view/View;II)V" not in s[s.index(title):j]:
    raise ValueError("unexpected layout")
p.write_text(s[:j]+'    invoke-static {v6, v0}, Lhr/drnas/regen/Dashboard;->attach(Landroid/app/Activity;Landroid/widget/LinearLayout;)V\n\n'+s[j:])
PY
cp -r demo "$tmp/app/assets/regen"
java -jar "$TOOLS/apktool.jar" b "$tmp/app" -o "$tmp/app.apk"
python3 - "$tmp" "$BASE_APK" <<'PY'
from pathlib import Path
import sys,zipfile
tmp=Path(sys.argv[1])
with zipfile.ZipFile(tmp/'app.apk','a') as z, zipfile.ZipFile(sys.argv[2]) as original:
    z.write(tmp/'dex/classes.dex','classes2.dex',compress_type=zipfile.ZIP_DEFLATED)
    for f in original.namelist():
        if f.startswith(('lib/','assets/')) and z.read(f)!=original.read(f):
            raise ValueError(f)
PY
"$BT/zipalign" -P 16 -f 4 "$tmp/app.apk" "$tmp/aligned.apk"
"$BT/apksigner" sign --ks "$KEYSTORE" --ks-pass env:STOREPASS --out "$OUT" "$tmp/aligned.apk"
"$BT/apksigner" verify --verbose "$OUT"
"$BT/zipalign" -c -P 16 4 "$OUT"
"$BT/aapt2" dump badging "$OUT" | head -n 10 || true
sha256sum "$OUT"
