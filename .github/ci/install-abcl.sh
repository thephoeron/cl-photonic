#!/bin/bash
# ABCL: the binary release from abcl.org, run on the Java 25 that the
# workflow installs: 1.10.0 is compiled for Java 25 and needs it.
source "$(dirname "$0")/lib.sh"
V=1.10.0
SHA=1ccd44d06136e0e79eb1c64be28d8d373d10711f35c78c4d27309e4159547132
fetch "https://abcl.org/releases/$V/abcl-bin-$V.tar.gz" abcl.tar.gz
check_sha abcl.tar.gz "$SHA"
tar tvzf abcl.tar.gz | sed -n 1,2p
tar xzf abcl.tar.gz -C "$LISP_HOME"
java -version 2>&1 | head -1
make_runner java -jar "$LISP_HOME/abcl-bin-$V/abcl.jar" --noinit --batch --load FILE
note "ABCL $V (abcl.org binary release)"
