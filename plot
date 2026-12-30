#!/bin/sh
exec "java" -Djava.awt.headless=true -cp "$(dirname "$0")/target/classes" lensing.plot.Plot "$@"
