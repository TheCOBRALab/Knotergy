// ViennaRNA energy parameters: vrna_params() and vrna_exp_params() scale the parameter set that
// is loaded now, also when they were called with the same model details before another set was
// loaded (vrna_params_dirty(), ViennaRNA 2.8.0), the G-quadruplex parameters have the values
// of ViennaRNA 2.8.0, and the scaled tables are ViennaRNA's at other temperatures too.
#include "helpers/files.hpp"

#include <ViennaRNA/model.hpp>
#include <ViennaRNA/params/basic.hpp>
#include <ViennaRNA/params/default.hpp>
#include <ViennaRNA/params/io.hpp>
#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>

namespace v = knotergy::viennarna;

namespace {

struct Free {
    void operator()(void* p) const { std::free(p); }
};
using Params = std::unique_ptr<v::vrna_param_t, Free>;
using ExpParams = std::unique_ptr<v::vrna_exp_param_t, Free>;

// Pair types: 1 CG, 2 GC, 3 GU, 4 UG, 5 AU, 6 UA, 7 non-standard.
using StackTable = std::array<std::array<int, NBPAIRS + 1>, NBPAIRS + 1>;

StackTable loaded_stack_energies() {
    StackTable table{};
    for (std::size_t i = 0; i <= NBPAIRS; ++i)
        for (std::size_t j = 0; j <= NBPAIRS; ++j) table[i][j] = v::stack37[i][j];
    return table;
}

// A parameter file that holds nothing but the stacking energies, each raised by `shift`
// (dcal/mol). Loading it leaves every other parameter as it is.
std::string stack_file(const StackTable& stack, int shift) {
    std::string text = "## RNAfold parameter file v2.0\n\n# stack\n";
    text += "/*  CG    GC    GU    UG    AU    UA    @  */\n";
    for (std::size_t i = 1; i <= NBPAIRS; ++i) {
        for (std::size_t j = 1; j <= NBPAIRS; ++j) {
            char entry[16];
            std::snprintf(entry, sizeof(entry), "%6d", stack[i][j] + shift);
            text += entry;
        }
        text += "\n";
    }
    return text + "\n# END\n";
}

// The parameters are global, and the tests of one run share them: this puts the stacking
// energies back when a test ends, however it ends.
struct RestoreStack {
    explicit RestoreStack(const StackTable& stack) : original(stack) {}
    RestoreStack(const RestoreStack&) = delete;
    RestoreStack& operator=(const RestoreStack&) = delete;
    ~RestoreStack() {
        v::vrna_params_load_from_string(stack_file(original, 0).c_str(), nullptr, 0);
    }
    StackTable original;
};

v::vrna_md_t default_model() {
    v::vrna_md_t md;
    v::vrna_md_set_default(&md);
    return md;
}

void expect_stack(const v::vrna_param_t& P, const StackTable& stack, int shift) {
    for (std::size_t i = 1; i <= NBPAIRS; ++i)
        for (std::size_t j = 1; j <= NBPAIRS; ++j)
            EXPECT_EQ(P.stack[i][j], stack[i][j] + shift) << "pair types " << i << "," << j;
}

void expect_stack(const v::vrna_exp_param_t& X, const StackTable& stack, int shift) {
    for (std::size_t i = 1; i <= NBPAIRS; ++i)
        for (std::size_t j = 1; j <= NBPAIRS; ++j)
            EXPECT_DOUBLE_EQ(X.expstack[i][j],
                             std::exp(-static_cast<double>(stack[i][j] + shift) * 10. / X.kT))
                << "pair types " << i << "," << j;
}

// Equal up to the last few bits, which the platform's exp() and fused multiply-add may change.
void expect_close(double value, double expected) {
    EXPECT_NEAR(value, expected, std::abs(expected) * 1e-12);
}

}  // namespace

// Load one set, scale, load another, scale with the same model details: the second tables are
// those of the second set. (ViennaRNA 2.7.2 and ThermoRNA up to 0.2.2 returned the first set's.)
TEST(ViennaRNAParams, ScalingUsesTheParameterSetLoadedLast) {
    const StackTable stack = loaded_stack_energies();
    const RestoreStack restore(stack);
    v::vrna_md_t md = default_model();

    Params P(v::vrna_params(&md));
    ExpParams X(v::vrna_exp_params(&md));
    expect_stack(*P, stack, 0);
    expect_stack(*X, stack, 0);

    // from a string
    ASSERT_EQ(v::vrna_params_load_from_string(stack_file(stack, 7).c_str(), "stack + 7", 0), 1);
    P.reset(v::vrna_params(&md));
    X.reset(v::vrna_exp_params(&md));
    expect_stack(*P, stack, 7);
    expect_stack(*X, stack, 7);
    EXPECT_STREQ(P->param_file, "stack + 7");
    EXPECT_STREQ(X->param_file, "stack + 7");

    // from a file
    const std::string path = knotergy_test::make_temp_dir() + "/stack.par";
    knotergy_test::write_text(path, stack_file(stack, -12));
    ASSERT_EQ(v::vrna_params_load(path.c_str(), VRNA_PARAMETER_FORMAT_DEFAULT), 1) << path;
    P.reset(v::vrna_params(&md));
    X.reset(v::vrna_exp_params(&md));
    expect_stack(*P, stack, -12);
    expect_stack(*X, stack, -12);
    EXPECT_STREQ(P->param_file, "stack.par");

    // NULL model details are the default ones
    P.reset(v::vrna_params(nullptr));
    expect_stack(*P, stack, -12);

    // and back
    ASSERT_EQ(v::vrna_params_load_from_string(stack_file(stack, 0).c_str(), nullptr, 0), 1);
    P.reset(v::vrna_params(&md));
    X.reset(v::vrna_exp_params(&md));
    expect_stack(*P, stack, 0);
    expect_stack(*X, stack, 0);
    EXPECT_STREQ(P->param_file, "");
}

// File names are UTF-8 on every platform. That matters on Windows, whose C library reads a char
// file name in the system's code page, and not every code page has a "Ψ".
TEST(ViennaRNAParams, FileNamesAreUTF8) {
    const StackTable stack = loaded_stack_energies();
    const RestoreStack restore(stack);
    v::vrna_md_t md = default_model();

    const std::string dir = knotergy_test::make_temp_dir() + "/Ψ parameters";
    knotergy_test::make_dir(dir);
    const std::string path = dir + "/stack.par";
    knotergy_test::write_text(path, stack_file(stack, 5));
    ASSERT_EQ(v::vrna_params_load(path.c_str(), VRNA_PARAMETER_FORMAT_DEFAULT), 1) << path;
    Params P(v::vrna_params(&md));
    expect_stack(*P, stack, 5);
    EXPECT_STREQ(P->param_file, "stack.par");
#ifdef _WIN32
    // '\\' separates folders there as well
    const std::string backslashed = dir + "\\stack.par";
    ASSERT_EQ(v::vrna_params_load(backslashed.c_str(), VRNA_PARAMETER_FORMAT_DEFAULT), 1);
    P.reset(v::vrna_params(&md));
    EXPECT_STREQ(P->param_file, "stack.par");
#endif

    const std::string saved = dir + "/saved.par";
    ASSERT_EQ(v::vrna_params_save(saved.c_str(), VRNA_PARAMETER_FORMAT_DEFAULT), 1) << saved;
    EXPECT_EQ(knotergy_test::file_text(saved).rfind("## RNAfold parameter file v2.0", 0), 0u);
}

// Loading is the only thing that marks the scaled tables as out of date: a file that could not
// be read at all changes nothing, and a second scaling without a load gives the same tables.
TEST(ViennaRNAParams, ScalingIsUnchangedWithoutALoad) {
    const StackTable stack = loaded_stack_energies();
    v::vrna_md_t md = default_model();
    Params P(v::vrna_params(&md));

    EXPECT_EQ(
        v::vrna_params_load("/nonexistent/knotergy/parameters.par", VRNA_PARAMETER_FORMAT_DEFAULT),
        0);
    Params Q(v::vrna_params(&md));
    ASSERT_NE(P.get(), Q.get());  // every call hands out its own copy
    expect_stack(*Q, stack, 0);
    EXPECT_EQ(std::memcmp(P->stack, Q->stack, sizeof(P->stack)), 0);
    EXPECT_EQ(std::memcmp(P->int22, Q->int22, sizeof(P->int22)), 0);
    EXPECT_EQ(P->MLclosing, Q->MLclosing);

    // other model details are scaled, not taken from the tables kept
    md.temperature = 50.0;
    Params T(v::vrna_params(&md));
    EXPECT_NE(T->stack[1][1], P->stack[1][1]);
    EXPECT_DOUBLE_EQ(T->temperature, 50.0);
}

// After changing a global parameter by hand, vrna_params_dirty() makes the next scaling use it.
TEST(ViennaRNAParams, DirtyAfterChangingAParameterDirectly) {
    v::vrna_md_t md = default_model();
    Params before(v::vrna_params(&md));
    ExpParams exp_before(v::vrna_exp_params(&md));

    v::ML_closing37 += 50;
    v::vrna_params_dirty();
    Params changed(v::vrna_params(&md));
    ExpParams exp_changed(v::vrna_exp_params(&md));
    v::ML_closing37 -= 50;
    v::vrna_params_dirty();
    Params after(v::vrna_params(&md));
    ExpParams exp_after(v::vrna_exp_params(&md));

    EXPECT_EQ(changed->MLclosing, before->MLclosing + 50);
    EXPECT_EQ(after->MLclosing, before->MLclosing);
    EXPECT_LT(exp_changed->expMLclosing, exp_before->expMLclosing);
    EXPECT_DOUBLE_EQ(exp_after->expMLclosing, exp_before->expMLclosing);
}

// ViennaRNA 2.8.0 converted the G-quadruplex parameters from kJ/mol to kcal/mol (they made
// quadruplexes about four times too stable). Values of ViennaRNA 2.8.0 itself at 37 C:
// gquad[L][l] for L layers and a total linker length l, in dcal/mol.
TEST(ViennaRNAParams, GQuadruplexParametersOfViennaRNA280) {
    EXPECT_EQ(v::GQuadAlpha37, -430);
    EXPECT_EQ(v::GQuadAlphadH, -2852);
    EXPECT_EQ(v::GQuadBeta37, 287);
    EXPECT_EQ(v::GQuadBetadH, 0);
    EXPECT_EQ(v::GQuadLayerMismatch37, 72);
    EXPECT_EQ(v::GQuadLayerMismatchH, 0);
    EXPECT_EQ(v::GQuadLayerMismatchMax, 1);

    v::vrna_md_t md = default_model();
    Params P(v::vrna_params(&md));
    EXPECT_EQ(P->gquad[2][3], -430);
    EXPECT_EQ(P->gquad[2][45], 649);
    EXPECT_EQ(P->gquad[3][3], -860);
    EXPECT_EQ(P->gquad[4][10], -693);
    EXPECT_EQ(P->gquad[5][21], -874);
    EXPECT_EQ(P->gquad[7][3], -2580);
    EXPECT_EQ(P->gquad[7][45], -1500);
    EXPECT_EQ(P->gquadLayerMismatch, 72);
    EXPECT_EQ(P->gquadLayerMismatchMax, 1);

    ExpParams X(v::vrna_exp_params(&md));
    EXPECT_DOUBLE_EQ(X->expgquad[2][3], 1071.5766424896128);
    EXPECT_DOUBLE_EQ(X->expgquad[4][10], 76431.082412565956);
    EXPECT_DOUBLE_EQ(X->expgquad[7][45], 37140565044.61721);
    EXPECT_DOUBLE_EQ(X->expgquadLayerMismatch, 0.31091900676770456);
}

// Away from 37 C ViennaRNA rescales every energy as a double. The Boltzmann factors and the
// G-quadruplex energies are computed from that value; only the integer tables hold it
// truncated. (ThermoRNA up to 0.2.2 truncated it first, which moved the Boltzmann factors by up
// to 2 %.) Values of ViennaRNA 2.8.0 itself, Turner 2004.
TEST(ViennaRNAParams, OtherTemperaturesMatchViennaRNA280) {
    v::vrna_md_t md = default_model();
    md.temperature = 25.0;
    Params P(v::vrna_params(&md));
    EXPECT_EQ(P->stack[1][1], -271);
    EXPECT_EQ(P->hairpin[4], 556);
    EXPECT_EQ(P->MLclosing, 1010);
    EXPECT_EQ(P->MLintern[1], -95);
    EXPECT_EQ(P->TerminalAU, 62);
    EXPECT_EQ(P->gquad[2][3], -523);
    EXPECT_EQ(P->gquad[4][10], -997);
    EXPECT_EQ(P->gquad[5][21], -1282);
    EXPECT_EQ(P->gquad[7][3], -3142);
    EXPECT_EQ(P->gquad[7][45], -2104);
    EXPECT_EQ(P->gquadLayerMismatch, 69);

    ExpParams X(v::vrna_exp_params(&md));
    expect_close(X->kT, 592.47473549999995);
    expect_close(X->expstack[1][1], 98.130501828612097);
    expect_close(X->expstack[5][6], 6.7150117120329762);
    expect_close(X->exphairpin[4], 8.2754129197806697e-05);
    expect_close(X->expbulge[1], 0.0010511792665005249);
    expect_close(X->expbulge[30], 3.1639581440780254e-05);
    expect_close(X->expinternal[4], 0.26858274173113034);
    expect_close(X->expinternal[30], 0.0026893059028810042);
    expect_close(X->expmismatchH[1][1][2], 16.436423660028996);
    expect_close(X->expmismatchI[5][3][4], 0.23170458118980625);
    expect_close(X->expmismatchM[2][1][3], 16.560775776737128);
    expect_close(X->expmismatchExt[6][4][1], 4.4456396187096425);
    expect_close(X->expdangle5[1][2], 1.3116113124570008);
    expect_close(X->expdangle3[3][1], 4.5177083314664532);
    expect_close(X->expint11[1][2][1][3], 0.8819904028879294);
    expect_close(X->expint21[2][5][1][2][3], 0.0044153025545381527);
    expect_close(X->expint22[1][6][1][2][3][4], 0.014499272938570347);
    expect_close(X->expninio[2][1], 0.30651403057315946);
    expect_close(X->expninio[2][5], 0.0063233442977398821);
    expect_close(X->expMLclosing, 3.9432946666912201e-08);
    expect_close(X->expMLintern[1], 4.9726220870942353);
    expect_close(X->expTermAU, 0.3489276917308694);
    expect_close(X->expDuplexInit, 0.0010204880219158044);
    expect_close(X->exptetra[0], 8.4858802950559862e-05);
    expect_close(X->exptri[0], 3.4369715324366251e-06);
    expect_close(X->exphex[0], 0.031873447556341201);
    expect_close(X->expgquad[2][3], 6818.403437705435);
    expect_close(X->expgquad[4][10], 20332309.138956081);
    expect_close(X->expgquad[7][45], 2646628009848588.);

    // without smoothing (pf_smooth = 0) the Boltzmann factors are those of the integer tables
    md.pf_smooth = 0;
    ExpParams T(v::vrna_exp_params(&md));
    EXPECT_DOUBLE_EQ(T->expstack[1][1], std::exp(-P->stack[1][1] * 10. / T->kT));
    EXPECT_DOUBLE_EQ(T->exphairpin[4], std::exp(-P->hairpin[4] * 10. / T->kT));
    EXPECT_LT(T->expstack[1][1], X->expstack[1][1]);

    md = default_model();
    md.temperature = 60.0;
    P.reset(v::vrna_params(&md));
    X.reset(v::vrna_exp_params(&md));
    EXPECT_EQ(P->stack[1][1], -179);
    EXPECT_EQ(P->gquad[2][3], -250);
    EXPECT_EQ(P->gquad[3][9], 99);
    EXPECT_EQ(P->gquad[7][3], -1502);
    EXPECT_EQ(P->gquad[7][45], -342);
    expect_close(X->expstack[1][1], 14.979810854520789);
    expect_close(X->exphairpin[4], 0.00019383576387718501);
    expect_close(X->expbulge[30], 0.0001114284690158737);
    expect_close(X->expmismatchM[2][1][3], 3.8690568006459944);
    expect_close(X->expint22[1][6][1][2][3][4], 0.036458109808931341);
    expect_close(X->expninio[2][5], 0.046174186386388601);
    expect_close(X->expMLclosing, 8.0563015339232547e-06);
    expect_close(X->expgquad[7][45], 175.2060488702495);
}
