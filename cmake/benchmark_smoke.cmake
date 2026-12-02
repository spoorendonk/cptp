# The benchmark_smoke ctest test (CMakeLists.txt): a seconds-long slice of the
# multi-capacity benchmark, so the harness behind the results table keeps
# working. run_multicap.py runs this build's cptp-solve on one base at m = 1
# and 2, one thread, a 2 s limit, into a scratch CSV, and multicap_table.py
# builds the table from it. Whether the runs solve does not matter; that each
# writes a row with a result and the table counts both does. Each run keeps
# its output (--logs), and multicap_table.py --check-logs finds every row's
# result in its log, as a new run's rows are checked before they are committed.
#
# Usage: cmake -DPYTHON=<exe> -DSOURCE_DIR=<root> -DSOLVE=<cptp-solve>
#              -DWORK_DIR=<dir> -P benchmark_smoke.cmake

set(csv "${WORK_DIR}/benchmark_smoke.csv")
set(logs "${WORK_DIR}/benchmark_smoke_logs")
file(REMOVE "${csv}")
file(REMOVE_RECURSE "${logs}")

execute_process(
    COMMAND "${PYTHON}" "${SOURCE_DIR}/benchmarks/run_multicap.py"
        --solve "${SOLVE}" --out "${csv}" --time-limit 2
        --rows 1 2 --configs t1 --bases B-n45-k6-54 --logs "${logs}"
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

# Every row against its log, with no PathWyse rows (header-only CSVs).
set(no_pw "${WORK_DIR}/benchmark_smoke_pw.csv")
file(WRITE "${no_pw}" "instance,set,algo,obj,time_s,status,timestamp,machine,pathwyse,note\n")
execute_process(
    COMMAND "${PYTHON}" "${SOURCE_DIR}/benchmarks/multicap_table.py" --bc "${csv}"
        --pwdefault "${no_pw}" --pwbucket "${no_pw}" --check-logs "${logs}"
    RESULT_VARIABLE rc)
if(NOT rc EQUAL 0)
    message(FATAL_ERROR "multicap_table.py --check-logs failed (exit ${rc})")
endif()
file(GLOB smoke_logs "${logs}/t1/*.log.gz")
list(LENGTH smoke_logs n)
if(NOT n EQUAL 2)
    message(FATAL_ERROR "expected 2 run logs in ${logs}/t1, found ${n}")
endif()
