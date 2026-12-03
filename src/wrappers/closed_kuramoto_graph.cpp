#include "common.hpp"

int main(int argc, char** argv) {
    static const char* usage =
        "Usage: ./closed_kuramoto_graph -N <value> -T <value> -d <value> -r <value> "
        "-w <value> -g <value> -k <value> [-p <path>] [-a <activity>] [-s <True/False>] "
        "[-t <True/False/Only>] [-x <Transient time>] -A <adj_matrix_file> "
        "[-b <True/False>]\n";
    return nco::wrappers::run_legacy_cli(argc, argv, false, true, false, false,
                                         "sin", usage);
}
