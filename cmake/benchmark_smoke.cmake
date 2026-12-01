# The benchmark_smoke ctest test (CMakeLists.txt): a seconds-long slice of the
# multi-capacity benchmark, so the harness behind the results table keeps
# working. run_multicap.py runs this build's cptp-solve on one base at m = 1
# and 2, one thread, a 2 s limit, into a scratch CSV, and multicap_table.py
# builds the table from it. Whether the runs solve does not matter; that each
# writes a row with a result and the table counts both does.
#
# Usage: cmake -DPYTHON=<exe> -DSOURCE_DIR=<root> -DSOLVE=<cptp-solve>
#              -DWORK_DIR=<dir> -P benchmark_smoke.cmake

set(csv "${WORK_DIR}/benchmark_smoke.csv")
file(REMOVE "${csv}")

execute_process(
    COMMAND "${PYTHON}" "${SOURCE_DIR}/benchmarks/run_multicap.py"
        --solve "${SOLVE}" --out "${csv}" --time-limit 2
        --rows 1 2 --configs t1 --bases B-n45-k6-54
    RESULT_VARIABLE rc)
if(NOT rc EQUAL 0)
    message(FATAL_ERROR "run_multicap.py failed (exit ${rc})")
endif()

execute_process(
    COMMAND "${PYTHON}" "${SOURCE_DIR}/benchmarks/multicap_table.py" --bc "${csv}"
    OUTPUT_VARIABLE table
    RESULT_VARIABLE rc)
if(NOT rc EQUAL 0)
    message(FATAL_ERROR "multicap_table.py failed (exit ${rc})")
endif()
message("${table}")

# One run in the one-thread column at m = 1 and at m = 2, and none at m = 5.
foreach(m 1 2)
    if(NOT table MATCHES "\n\\| ${m} \\| [01], [0-9.]+ s \\|")
        message(FATAL_ERROR "the table has no one-thread run at m = ${m}")
    endif()
endforeach()
if(NOT table MATCHES "\n\\| 5 \\| - \\|")
    message(FATAL_ERROR "the table has a one-thread run at m = 5, which the smoke did not run")
endif()
