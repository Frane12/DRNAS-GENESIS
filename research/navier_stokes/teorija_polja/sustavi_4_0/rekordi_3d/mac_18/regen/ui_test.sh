#!/usr/bin/env bash
# Requires the same Android platform and compiler as build.sh, Maven, Java 17+.
set -euo pipefail
cd "$(dirname "$0")"
B=${TOOLS:?set TOOLS to the absolute path of the build tools directory}
mkdir -p "$B/deps" "$B/androidjars"
mvn "$@" -B -f ui-pom.xml org.apache.maven.plugins:maven-dependency-plugin:3.8.1:copy-dependencies -DoutputDirectory="$B/deps"
for ver in 11-robolectric-6757853-i7 15-robolectric-12650502-i7;do
    pkg=android-all-instrumented
    jar="$pkg-$ver.jar"
    if [[ ! -s "$B/androidjars/$jar" ]];then
        curl -fsSL "https://repo.maven.apache.org/maven2/org/robolectric/$pkg/$ver/$jar" -o "$B/androidjars/$jar"
    fi
done
(cd "$B/androidjars" && sha256sum -c - <<'HASH'
7f4accae465a47e75e7591877b98e71fb982a908cffc4ba4b3ca0319cb6a0a10  android-all-instrumented-11-robolectric-6757853-i7.jar
33c2d7cc4186d4605269d5d411fa1818972c5b30a9f70bfbbd3d430b076af52f  android-all-instrumented-15-robolectric-12650502-i7.jar
HASH
)
mkdir -p "$B/testclasses" "$B/jdeps"
for f in "$B"/deps/*.aar; do unzip -p "$f" classes.jar > "$B/jdeps/$(basename "$f").jar"; done
cp=$(find "$B/deps" "$B/jdeps" -name '*.jar' | paste -sd:)
java -jar "$B/ecj.jar" -1.8 -proc:none -classpath "$B/android-35/android.jar:$cp" -d "$B/testclasses" app/*.java DashboardTest.java > "$B/testcompile" 2>&1 || { head -30 "$B/testcompile"; exit 1; }
java -Drobolectric.dependency.dir="$B/androidjars" -Drobolectric.offline=true -cp "$B/testclasses:$cp:$B/androidjars/*" org.junit.runner.JUnitCore hr.drnas.regen.DashboardTest > "$B/robo" 2>&1 || { head -25 "$B/robo";exit 1; }
cat "$B/robo"
