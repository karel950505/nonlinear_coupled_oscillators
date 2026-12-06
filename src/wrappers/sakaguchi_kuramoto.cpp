#include "model_cli.hpp"

int main(int argc, char** argv) {
    return nco::wrappers::run_model_cli(argc, argv,
                                        nco::Model::SakaguchiKuramoto);
}
