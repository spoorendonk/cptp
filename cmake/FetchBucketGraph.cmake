include(FetchContent)

# bucket-graph-spprc (header-only, MIT; its LICENSE comes with the source): the
# ng-path labeling behind labeling_root=ng, the default. SYSTEM keeps its headers out of our
# warnings and clang-tidy.
FetchContent_Declare(bgspprc
    GIT_REPOSITORY https://github.com/spoorendonk/bucket-graph-spprc.git
    # A commit until the library's next tag: no tag has path_bounds() and
    # label_path_bounds() yet.
    GIT_TAG a6596440ed6603aba93801a28552e9e7b58c9bdf
    SYSTEM
)
FetchContent_MakeAvailable(bgspprc)
