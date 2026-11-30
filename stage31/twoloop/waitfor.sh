#!/bin/zsh
# wait until a file contains a pattern or a pid is gone
until grep -q "$2" "$1" 2>/dev/null || ! kill -0 $3 2>/dev/null; do sleep 5; done
