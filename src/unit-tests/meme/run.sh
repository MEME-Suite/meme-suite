#!/bin/sh
# Build and run the MEME C unit tests (libcheck), one binary per part.
# Called by `make unit-test-meme` from the src/ build directory; the Makefile
# passes CC CFLAGS DEFS LIBXML2_CFLAGS LIBXML2_LIBS in the environment.
#   PARTS="em_stats output"   parts to build (default: all in parts.txt)
#   CHECK_PREFIX=/dir         prefix holding include/check.h and lib/libcheck
# Without libcheck the script prints a message and exits 0 (tests skipped).
set -u
SRCDIR=${SRCDIR:-$(cd "$(dirname "$0")/../.." && pwd)}
BUILD=${BUILD:-$(pwd)}
UT=$SRCDIR/unit-tests/meme
# libcheck forks each test unless CK_FORK=no. Tests share global state set up
# by init_meme, and some parts abort without fork, so force it on.
CK_FORK=yes
export CK_FORK
CC=${CC:-gcc}
CHECK_PREFIX=${CHECK_PREFIX:-}
if [ -z "${PARTS:-}" ]; then
	PARTS=$(cut -f1 "$UT/parts.txt")
fi

# Locate libcheck: explicit prefix, then pkg-config, then the default paths.
CHECK_CFLAGS=
CHECK_LIBS="-lcheck -lm -lpthread -lrt -lsubunit"
if [ -n "$CHECK_PREFIX" ]; then
	CHECK_CFLAGS="-I$CHECK_PREFIX/include"
	CHECK_LIBS="-L$CHECK_PREFIX/lib -Wl,-rpath,$CHECK_PREFIX/lib -lcheck -lm -lpthread -lrt"
elif pkg-config --exists check 2>/dev/null; then
	CHECK_CFLAGS=$(pkg-config --cflags check)
	CHECK_LIBS=$(pkg-config --libs check)
else
	CHECK_LIBS="-lcheck -lm -lpthread -lrt"
fi
# Every product goes into a per-run directory, so the source tree stays clean
# and concurrent runs do not collide.
OUT=$(mktemp -d "$BUILD/unit-test-meme.XXXXXX") || exit 1
trap 'rm -rf "$OUT"' EXIT
trap 'exit 130' INT TERM HUP
printf '#include <check.h>\nint main(void){return srunner_create(0)==0;}\n' > "$OUT/probe.c"
if ! $CC $CHECK_CFLAGS "$OUT/probe.c" $CHECK_LIBS -o "$OUT/probe" >/dev/null 2>&1; then
	echo "unit-test-meme: SKIPPED, libcheck (check.h, -lcheck) not found."
	echo "  Install it (e.g. conda-forge 'check') and rerun with CHECK_PREFIX=<prefix>."
	exit 0
fi

# The meme objects are built by `make -C parallel meme` (src/meme-*.o). meme.c
# defines main() under MEME_MAIN: rename it so the test's main() wins.
for o in "$BUILD"/meme-*.o; do
	[ -f "$o" ] || { echo "unit-test-meme: no meme objects in $BUILD, build meme first" >&2; exit 1; }
done
OBJS=
for o in "$BUILD"/meme-*.o; do
	case $o in
	*/meme-meme.o)
		objcopy --redefine-sym main=meme_cli_main "$o" "$OUT/meme-meme-nomain.o"
		o=$OUT/meme-meme-nomain.o
		;;
	esac
	OBJS="$OBJS $o"
done

fail=0
for p in $PARTS; do
	src=$UT/test_$p.c
	[ -f "$src" ] || { echo "unit-test-meme: no such part: $p" >&2; fail=1; continue; }
	echo "== part $p"
	# CFLAGS keeps the project's -std=gnu89; the tests need C99 declarations in for loops.
	$CC $CFLAGS ${DEFS:-} -std=gnu99 -I"$SRCDIR" -I"$BUILD" -I"$BUILD/.." -I"$SRCDIR/.." \
		${LIBXML2_CFLAGS:-} $CHECK_CFLAGS -I"$UT" -c "$src" -o "$OUT/test_$p.o" || { fail=1; continue; }
	"$BUILD/../libtool" --mode=link --tag=CC $CC $CFLAGS "$OUT/test_$p.o" $OBJS \
		"$BUILD/libcommon.la" ${LIBXML2_LIBS:-} $CHECK_LIBS -lz -lm -o "$OUT/test_$p" >"$OUT/link_$p.log" 2>&1 \
		|| { echo "link failed:"; cat "$OUT/link_$p.log"; fail=1; continue; }
	(cd "$OUT" && ./test_$p) || fail=1
done
exit $fail
