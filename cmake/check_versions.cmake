# The version_sync ctest test (CMakeLists.txt): CMake's project(VERSION) is
# the one source of cptp's version, and pyproject.toml, CITATION.cff, the
# README's software citation and docs/cpp.md's FetchContent tag each say the
# same. A tag names a release only once it is pushed, so bump them together
# at a release. They name Zenodo's concept DOI, not the version's, which
# Zenodo issues only after the tag.
#
# Usage: cmake -DVERSION=<PROJECT_VERSION> -DSOURCE_DIR=<repository root>
#              -P check_versions.cmake

set(mismatches "")

# The one line of FILE matching REGEX, whose first group is the version;
# WHAT names that line in the report.
function(check_version file what regex)
    file(STRINGS "${SOURCE_DIR}/${file}" lines REGEX "${regex}")
    list(LENGTH lines count)
    if(NOT count EQUAL 1)
        set(mismatches "${mismatches}\n  ${file} (${what}): ${count} matching lines, expected one"
            PARENT_SCOPE)
        return()
    endif()
    string(REGEX MATCH "${regex}" _ "${lines}")
    if(NOT CMAKE_MATCH_1 STREQUAL VERSION)
        set(mismatches "${mismatches}\n  ${file} (${what}): ${CMAKE_MATCH_1}" PARENT_SCOPE)
    endif()
endfunction()

check_version(pyproject.toml "version" "^version = \"([^\"]*)\"$")
check_version(CITATION.cff "version" "^version: \"([^\"]*)\"$")
check_version(README.md "BibTeX version" "^ +version += {([^}]*)},?$")
check_version(docs/cpp.md "FetchContent tag" "^ +GIT_TAG +v([^ )]*)\\)$")

if(mismatches)
    message(FATAL_ERROR "CMakeLists.txt's project(VERSION) is ${VERSION}, "
                        "but these say otherwise:${mismatches}")
endif()
