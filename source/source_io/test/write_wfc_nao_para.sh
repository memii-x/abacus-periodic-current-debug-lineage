#!/bin/bash -e

np=`cat /proc/cpuinfo | grep "cpu cores" | uniq| awk '{print $NF}'`
echo "nprocs in this machine is $np"

for i in 4;do
    if [[ $i -gt $np ]];then
        continue
    fi
    echo "TEST in parallel, nprocs=$i"
    mpirun -np $i ./MODULE_IO_write_wfc_nao
    if [[ $? -ne 0 ]]; then
        echo -e "\e[1;33m [  FAILED  ] \e[0m"\
			"execute UT with $i cores error."
        exit 1
    fi
    ABACUS_RT_WFC=batch OMP_NUM_THREADS=2 mpirun -np "$i" ./MODULE_IO_write_wfc_nao \
        --gtest_filter=WriteWfcLcaoTest.ExplicitDirectoryKeepsComplexNativeBinaryAndStepNames
    break
done
