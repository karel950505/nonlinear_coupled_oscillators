#include "common.hpp"

int main(int argc, char** argv) {
    static const char* usage =
        "Usage: ./alz_control_units -N <value> -T <value> -d <value> -r <value> "
        "-w <value> -g <value> -k <value> [-p <path>] [-a <activity>] "
        "[-c <control_units>] [-s <True/False>] [-t <True/False/Only>] "
        "[-x <Transient time>] [-b <True/False>] [-m <Influential/Absorbant>] "
        "[-e <True/False>]\n";
    return nco::wrappers::run_legacy_cli(argc, argv, true, false, true, false,
                                         "phase", usage);
}
