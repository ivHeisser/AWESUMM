#!/bin/sh
for suffix in '0.0' '0.001' '0.0001' '0.00001'
do
	cp -p "GRAD_TEST_${suffix}/grad_test.dat" "output/${suffix}.dat"
done

