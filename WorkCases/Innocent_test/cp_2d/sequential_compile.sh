#!/bin/sh
make simulator
cd ../../..
gmake DB=db_tree CASE=WorkCases/Innocent/cp_2d/proof_of_concept wlt_3d
