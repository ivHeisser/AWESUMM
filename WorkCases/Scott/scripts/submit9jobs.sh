#!/bin/sh -f


bsub < myscript_MA11.bsub
bsub < myscript_MA12.bsub
bsub < myscript_MA13.bsub

bsub < myscript_MA21.bsub
bsub < myscript_MA22.bsub
bsub < myscript_MA23.bsub

bsub < myscript_MA31.bsub
bsub < myscript_MA32.bsub
bsub < myscript_MA33.bsub

exit 0
