#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace nco {

// Runtime selection of the oscillator model.
//   Kuramoto: f_k = W_k + Gamma_k cos(y_k) + K_k * sum_l sin(y_l - y_k)
//   ALZ:      f_k = W_k + Gamma_k cos(y_k) + K_k * sum_l cos(y_l)
// New models are appended so legacy enum values stay stable.
enum class Model {
    Kuramoto,
    ALZ,
    SakaguchiKuramoto,
    Winfree,
    ThetaNeuron,
    StuartLandau,
    FitzHughNagumo,
    VanDerPol,
    Rossler,
    Lorenz
};

// Ring = periodic nearest neighbours within +/- range (self excluded).
// Graph = explicit weighted adjacency (0/1 per row for the modern graph tools,
//         arbitrary weights for the legacy kuramoto_random_graph input).
enum class Topology { Ring, Graph };

// Random graph generation mode (implies Topology::Graph).
enum class GraphGenerator { None, ErdosRenyi, WattsStrogatz, BarabasiAlbert, RingRewire };

// How control ("independent") units participate in the coupling sum.
//   None              : every neighbour contributes.
//   Influential       : only non-control nodes receive coupling.
//   AbsorbantControls : only neighbours that are control units contribute.
//   AbsorbantOthers   : only neighbours that are non-control units contribute.
enum class ControlMode {
    None,
    Influential,
    AbsorbantControls,
    AbsorbantOthers
};

// Output observable. Phase/Sin/Cos are the legacy phase-oscillator choices;
// the remaining values select a state component for multi-dimensional models.
enum class Activity {
    Phase,
    Sin,
    Cos,
    Real,
    Imag,
    Amplitude,
    V,
    Recovery,
    X,
    Y,
    Z
};
enum class TriState { False, True, Only };

// Which filename layout / writer behaviour to use.
//   ModernControl / ModernNoControl : createFileName / createFileNameII.
//   ModernGraph                     : graph solver manual naming (pert before transposed).
//   LegacyParam                     : <outdir>binarized_activity_<act>_<input>.
//   LegacyGraph                     : <outdir>{binarized_activity_,transposed_binarized_activity_,phase_}<input>.
enum class OutputNaming {
    ModernControl,
    ModernNoControl,
    ModernGraph,
    LegacyParam,
    LegacyGraph
};

struct ModelParameters {
    // Sakaguchi-Kuramoto phase lag.
    double phaseLag = 0.0;

    // Theta neuron pulse sharpness. The excitability eta is carried by W.
    double thetaPulsePower = 2.0;

    // Stuart-Landau bifurcation parameter.
    double stuartLandauMu = 1.0;

    // FitzHugh-Nagumo parameters.
    double fhnEpsilon = 0.08;
    double fhnA = 0.7;
    double fhnB = 0.8;
    double fhnCurrent = 0.5;

    // Van der Pol damping.
    double vdpMu = 1.0;

    // Rossler parameters.
    double rosslerA = 0.2;
    double rosslerB = 0.2;
    double rosslerC = 5.7;

    // Lorenz parameters.
    double lorenzSigma = 10.0;
    double lorenzRho = 28.0;
    double lorenzBeta = 8.0 / 3.0;
};

struct Neighbor {
    int index = -1;
    double weight = 1.0;
    // Unwrapped neighbour label used by the legacy control-unit membership
    // tests (the legacy solvers check IsInList(l-N) on the tiled neighbour
    // index, which is wrong at the array boundaries). -1 means "use index".
    int controlIndex = -1;
};

struct SimConfig {
    // Problem size. TimeSteps is computed from T and deltaT.
    int N = 0;
    int T = 0;
    double deltaT = 0.0;
    int range = 0;

    // Generated per-node parameters. Used when Wk/Gammak/Kk are empty.
    double W = 0.0;
    double Gamma = 0.0;
    double K = 0.0;

    // Optional per-node parameters (legacy input files / advanced use).
    std::vector<double> Wk;
    std::vector<double> Gammak;
    std::vector<double> Kk;

    Model model = Model::Kuramoto;
    ModelParameters modelParams;
    Topology topology = Topology::Ring;
    GraphGenerator graphGenerator = GraphGenerator::None;
    double erProbability = 0.0;
    int wsK = 0;
    double wsRewireProbability = 0.0;
    int baM = 0;
    double ringRewireProbability = 0.0;
    ControlMode controlMode = ControlMode::None;
    int controlUnitsCount = 0;
    std::vector<int> controlUnits;
    bool exclusive = false;

    Activity activity = Activity::Phase;
    bool perturbation = false;
    TriState transposed = TriState::False;
    bool binarize = false;
    int transient = 0;
    std::string path = "./";

    // Optional input files. Empty strings mean "not supplied".
    std::string adjFile;    // graph adjacency (N lines of 0/1 characters)
    std::string icFile;     // N * stateDim node-major initial-state values
    std::string cuFile;     // control-unit indices
    std::string paramFile;  // legacy N,T,deltaT,range,W[],Gamma[],K[],phases[] file

    OutputNaming naming = OutputNaming::ModernNoControl;
    std::string legacyInputName;  // argument used by the legacy naming builders
    std::string legacyActivity;   // activity string used by LegacyParam naming

    // 0 means seed from the clock (legacy behaviour); non-zero is reproducible.
    std::uint64_t seed = 0;

    // Match the legacy GSL driver defaults: hstart=1e-6, epsabs=1e-6, epsrel=0.
    double absTol = 1e-6;
    double relTol = 0.0;
    double hstart = 1e-6;

    // Legacy cumulative wrappers write these files in the current directory.
    bool writeInitialConditions = false;
    bool writeControlUnits = false;

    // Pre-loaded state / graph (legacy wrappers fill these directly).
    std::vector<double> initialState;
    std::vector<std::vector<Neighbor>> adjacency;
};

std::string to_string(Model model);
std::string to_string(Activity activity);
std::string to_string(ControlMode mode);
std::string to_string(GraphGenerator generator);

bool parse_bool(const std::string& text, bool& out);
bool parse_tristate(const std::string& text, TriState& out);
bool parse_activity(const std::string& text, Activity& out);
bool parse_model(const std::string& text, Model& out);
bool parse_control_mode(const std::string& text, ControlMode& out);

}  // namespace nco
