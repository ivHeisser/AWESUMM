#!/bin/sh
# compilation of various targets
TITLE="The testing suite for AWCM code developers"
VERSION="061030"

list_db="\
	db_lines \
	db_wrk"
list_ca="\
	SmallVortexArrayTest1/case_small_vortex_array \
	EllipticTest1/case_elliptic_poisson \
	channel_incompressible/case_channel_incompressible \
	channel_compressible/channel_compressible"
#list_ca="SmallVortexArrayTest1/case_small_vortex_array"
#echo "DO NOT FORGET TO CHANGE IT"
list_ta="\
	wlt_3d \
	inter \
	convert \
	spectrum \
	spectrum_adaptive \
	vis \
	int"

function err {
    echo -e "\tRun as \"sh TestCases/util/RUN.sh\" from the main directory or"
    echo -e "\tas \"sh util/RUN.sh\" from the directory TestCases or"
    echo -e "\tas \"sh RUN.sh\" from the directory util"
    echo -e "\tTwo optional parameters: output stream name, error stream name"
    exit 1
}

# set output streams
o1=/dev/null
o2=/dev/null
if [ "$1" ]; then o1=TestCases/$1; fi
if [ "$2" ]; then o2=TestCases/$2; fi

function cmd_run() {
    echo "[-----" >> $o1
    echo "[     $*" >> $o1
    echo "[-----" >> $o1
    echo "[-----" >> $o2
    echo "[     $*" >> $o2
    echo "[-----" >> $o2
    $* 1>>$o1 2>>$o2
    return $?
}

# print invitation message
echo -e "\t$TITLE. Version $VERSION"

# check the current directory
if [ -f RUN.sh ]; then cd ../../
elif [ -f util/RUN.sh ]; then cd ..
elif [ ! -d TestCases ]; then err
fi

if [ ! $WLT_COMPILE_HOSTNAME ]; then
    echo "Please define WLT_COMPILE_HOSTNAME"
    exit 1
fi

echo "#--------------------------"
echo "#     compilation test [ TestCases/util/RUN.sh ]"
echo "#--------------------------"

for da in $list_db; do
for ca in $list_ca; do
for ta in $list_ta; do
    
    cd=`echo $ca | \sed -e "s/\/.*//"`
    \mkdir -p "TestCases/${cd}/results"

    cmd_run gmake clean
    cmd_run gmake WLT_COMPILE_HOSTNAME=$HOSTNAME DB=$da CASE=TestCases/$ca $ta
    cr=$?
    if [ $cr -eq 0 ]; then
	echo -ne "  [OK]    \t"
    else
	echo -ne "  [FAILED]\t"
    fi
    echo -e "$da\t$ca\t$ta"
done
done
done

exit 0
