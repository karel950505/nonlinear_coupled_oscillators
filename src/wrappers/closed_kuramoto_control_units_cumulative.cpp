#include "common.hpp"

int main(int argc, char** argv) {
    static const char* usage =
        "Usage: ./closed_kuramoto_control_units_cumulative -N <value> -T <value> "
        "-d <value> -r <value> -w <value> -g <value> -k <value> [-p <path>] "
        "[-a <activity>] [-c <control_units>] [-s <True/False>] "
        "[-t <True/False/Only>] [-x <Transient time>] [-b <True/False>] "
        "[-i <random/file>] [-f <initial_conditions_file>] "
        "[-u <random/file>] [-v <control_units_file>] "
        "[-m <Influential/Absorbant>] [-e <True/False>]\n";
    return nco::wrappers::run_legacy_cli(argc, argv, false, false, true, true,
                                         "phase", usage);
}
