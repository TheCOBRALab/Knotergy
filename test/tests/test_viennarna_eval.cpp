// ViennaRNA loop energies: vrna_E_internal() applies the salt correction and noGUclosure on top
// of the loop energy, the stem energies pick a mismatch or dangle by the neighbours given, and
// hairpins use the special-loop tables. vrna_en_stack(), vrna_en_bulge() and vrna_en_internal()
// (ViennaRNA 2.8.0) are the three kinds of loop vrna_E_internal() covers, on their own.
#include <ViennaRNA/eval/exterior.hpp>
#include <ViennaRNA/eval/hairpin.hpp>
#include <ViennaRNA/eval/internal.hpp>
#include <ViennaRNA/eval/multibranch.hpp>
#include <ViennaRNA/model.hpp>
#include <ViennaRNA/params/basic.hpp>
#include <ViennaRNA/params/salt.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>

namespace v = knotergy::viennarna;

namespace {

struct FreeParams {
    void operator()(v::vrna_param_t* P) const { std::free(P); }
};
using Params = std::unique_ptr<v::vrna_param_t, FreeParams>;

Params make_params(double salt, int no_gu_closure) {
    v::vrna_md_t md;
    v::vrna_md_set_default(&md);
    md.salt = salt;
    md.noGUclosure = no_gu_closure;
    return Params(v::vrna_params(&md));
}

// Pair types: 1 CG, 2 GC, 3 GU, 4 UG, 5 AU, 6 UA. Bases: 1 A, 2 C, 3 G, 4 U.
constexpr unsigned int CG = 1, GC = 2, GU = 3, UG = 4, AU = 5, UA = 6;

bool closed_by_gu(unsigned int t1, unsigned int t2) {
    return t1 == GU || t1 == UG || t2 == GU || t2 == UG;
}

}  // namespace

// The model options change nothing but their own corrections.
TEST(ViennaRNAEval, InternalModelOptionsOnlyAddTheirCorrections) {
    Params P = make_params(VRNA_MODEL_DEFAULT_SALT, 0);
    Params G = make_params(VRNA_MODEL_DEFAULT_SALT, 1);
    Params S = make_params(0.05, 0);
    for (unsigned int n1 = 0; n1 <= 33; ++n1)
        for (unsigned int n2 = 0; n2 <= 33; ++n2) {
            const unsigned int backbones = n1 + n2 + 2;
            const int salt =
                (n1 == 0 && n2 == 0) ? S->SaltStack
                : (backbones <= MAXLOOP + 1)
                    ? S->SaltLoop[backbones]
                    : v::vrna_salt_loop_int(backbones, S->model_details.salt, S->temperature + K0,
                                            S->model_details.backbone_length);
            for (unsigned int t1 = 1; t1 <= NBPAIRS; ++t1)
                for (unsigned int t2 = 1; t2 <= NBPAIRS; ++t2)
                    for (int a = 0; a <= 4; a += 2)
                        for (int b = 0; b <= 4; b += 2)
                            for (int c = 1; c <= 4; c += 3)
                                for (int d = 1; d <= 4; d += 3) {
                                    const int e =
                                        v::vrna_E_internal(n1, n2, t1, t2, a, b, c, d, P.get());
                                    const bool forbidden = (n1 + n2 > 0) && closed_by_gu(t1, t2);
                                    ASSERT_EQ(
                                        v::vrna_E_internal(n1, n2, t1, t2, a, b, c, d, G.get()),
                                        forbidden ? INF : e)
                                        << n1 << "x" << n2 << " types " << t1 << "," << t2;
                                    ASSERT_EQ(
                                        v::vrna_E_internal(n1, n2, t1, t2, a, b, c, d, S.get()),
                                        e + salt)
                                        << n1 << "x" << n2 << " types " << t1 << "," << t2;
                                }
        }
}

TEST(ViennaRNAEval, InternalForbidsGUClosingPairsWithNoGUClosure) {
    Params P = make_params(VRNA_MODEL_DEFAULT_SALT, 0);
    Params G = make_params(VRNA_MODEL_DEFAULT_SALT, 1);
    EXPECT_EQ(v::vrna_E_internal(1, 2, GU, CG, 1, 2, 3, 4, G.get()), INF);
    EXPECT_EQ(v::vrna_E_internal(2, 2, CG, UG, 1, 2, 3, 4, G.get()), INF);
    EXPECT_EQ(v::vrna_E_internal(0, 3, GU, GC, 1, 2, 3, 4, G.get()), INF);  // bulge
    EXPECT_EQ(v::vrna_E_internal(1, 2, CG, AU, 1, 2, 3, 4, G.get()),
              v::vrna_E_internal(1, 2, CG, AU, 1, 2, 3, 4, P.get()));
    // a stack is not a loop
    EXPECT_EQ(v::vrna_E_internal(0, 0, GU, CG, 1, 2, 3, 4, G.get()),
              v::vrna_E_internal(0, 0, GU, CG, 1, 2, 3, 4, P.get()));
}

TEST(ViennaRNAEval, InternalAddsSaltCorrections) {
    Params P = make_params(VRNA_MODEL_DEFAULT_SALT, 0);
    Params S = make_params(0.05, 0);
    ASSERT_NE(S->SaltLoop[7], 0);
    ASSERT_NE(S->SaltStack, 0);
    EXPECT_EQ(v::vrna_E_internal(2, 3, CG, GC, 1, 2, 3, 4, S.get()),
              v::vrna_E_internal(2, 3, CG, GC, 1, 2, 3, 4, P.get()) + S->SaltLoop[7]);
    EXPECT_EQ(v::vrna_E_internal(0, 0, CG, GC, 1, 2, 3, 4, S.get()),
              v::vrna_E_internal(0, 0, CG, GC, 1, 2, 3, 4, P.get()) + S->SaltStack);
    // loops longer than the table: the correction is computed
    EXPECT_NE(v::vrna_E_internal(20, 20, CG, GC, 1, 2, 3, 4, S.get()),
              v::vrna_E_internal(20, 20, CG, GC, 1, 2, 3, 4, P.get()));
}

TEST(ViennaRNAEval, StemEnergies) {
    Params P = make_params(VRNA_MODEL_DEFAULT_SALT, 0);
    EXPECT_EQ(v::vrna_E_multibranch_stem(CG, -1, -1, P.get()), P->MLintern[CG]);
    EXPECT_EQ(v::vrna_E_multibranch_stem(AU, -1, -1, P.get()), P->MLintern[AU] + P->TerminalAU);
    EXPECT_EQ(v::vrna_E_multibranch_stem(CG, 2, -1, P.get()), P->MLintern[CG] + P->dangle5[CG][2]);
    EXPECT_EQ(v::vrna_E_multibranch_stem(CG, -1, 3, P.get()), P->MLintern[CG] + P->dangle3[CG][3]);
    EXPECT_EQ(v::vrna_E_multibranch_stem(GU, 2, 3, P.get()),
              P->MLintern[GU] + P->mismatchM[GU][2][3] + P->TerminalAU);
    EXPECT_EQ(v::vrna_E_exterior_stem(CG, -1, -1, P.get()), 0);
    EXPECT_EQ(v::vrna_E_exterior_stem(UG, 2, 3, P.get()), P->mismatchExt[UG][2][3] + P->TerminalAU);
    EXPECT_EQ(v::vrna_E_exterior_stem(CG, 2, -1, P.get()), P->dangle5[CG][2]);
}

TEST(ViennaRNAEval, HairpinEnergies) {
    Params P = make_params(VRNA_MODEL_DEFAULT_SALT, 0);
    // no special loops of length 5: the loop term plus the terminal mismatch
    EXPECT_EQ(v::vrna_E_hairpin(5, CG, 1, 2, "CAAAAAG", P.get()),
              P->hairpin[5] + P->mismatchH[CG][1][2]);
    // a tabulated tetraloop has its own energy
    ASSERT_GE(std::strlen(P->Tetraloops), 6u);
    const std::string tetraloop(P->Tetraloops, 6);
    EXPECT_EQ(v::vrna_E_hairpin(4, CG, 1, 2, tetraloop.c_str(), P.get()), P->Tetraloop_E[0]);

    Params S = make_params(0.05, 0);
    EXPECT_EQ(v::vrna_E_hairpin(5, CG, 1, 2, "CAAAAAG", S.get()),
              S->hairpin[5] + S->mismatchH[CG][1][2] + S->SaltLoop[6]);
}

// Values of ViennaRNA 2.8.0 itself (Turner 2004, 37 C), in dcal/mol.
TEST(ViennaRNAEval, StackBulgeAndInternalMatchViennaRNA) {
    Params P = make_params(VRNA_MODEL_DEFAULT_SALT, 0);
    EXPECT_EQ(v::vrna_en_stack(CG, GC, P.get()), -330);
    EXPECT_EQ(v::vrna_en_stack(GU, UG, P.get()), -50);
    EXPECT_EQ(v::vrna_en_stack(AU, UA, P.get()), -90);

    EXPECT_EQ(v::vrna_en_bulge(0, CG, GC, P.get()), -330);  // no unpaired nucleotide: the stack
    EXPECT_EQ(v::vrna_en_bulge(1, CG, GC, P.get()), 50);    // one: the stack is kept
    EXPECT_EQ(v::vrna_en_bulge(1, AU, GU, P.get()), 240);
    EXPECT_EQ(v::vrna_en_bulge(2, CG, GC, P.get()), 280);
    EXPECT_EQ(v::vrna_en_bulge(3, CG, AU, P.get()), 370);  // from two on: the helix ends
    EXPECT_EQ(v::vrna_en_bulge(3, GU, UG, P.get()), 420);
    EXPECT_EQ(v::vrna_en_bulge(30, CG, GC, P.get()), 610);
    EXPECT_EQ(v::vrna_en_bulge(31, CG, GC, P.get()), 613);  // beyond the table
    EXPECT_EQ(v::vrna_en_bulge(40, AU, CG, P.get()), 691);

    EXPECT_EQ(v::vrna_en_internal(1, 1, CG, GC, 1, 2, 3, 4, P.get()), -40);
    EXPECT_EQ(v::vrna_en_internal(2, 1, CG, GC, 1, 2, 3, 4, P.get()), 230);
    EXPECT_EQ(v::vrna_en_internal(1, 2, CG, GC, 1, 2, 3, 4, P.get()), 230);
    EXPECT_EQ(v::vrna_en_internal(2, 2, CG, GC, 1, 2, 3, 4, P.get()), 150);
    EXPECT_EQ(v::vrna_en_internal(2, 3, CG, GC, 1, 2, 3, 4, P.get()), 260);
    EXPECT_EQ(v::vrna_en_internal(1, 5, CG, GC, 1, 2, 3, 4, P.get()), 440);
    EXPECT_EQ(v::vrna_en_internal(4, 6, CG, GC, 1, 2, 3, 4, P.get()), 370);
    EXPECT_EQ(v::vrna_en_internal(20, 20, CG, GC, 1, 2, 3, 4, P.get()), 401);
}

// What a stack and a bulge are made of.
TEST(ViennaRNAEval, StackAndBulgeTerms) {
    Params P = make_params(VRNA_MODEL_DEFAULT_SALT, 0);
    Params G = make_params(VRNA_MODEL_DEFAULT_SALT, 1);
    Params S = make_params(0.05, 0);
    for (unsigned int t1 = 1; t1 <= NBPAIRS; ++t1)
        for (unsigned int t2 = 1; t2 <= NBPAIRS; ++t2) {
            const int stack = P->stack[t1][t2];
            const int ends = (t1 > 2 ? P->TerminalAU : 0) + (t2 > 2 ? P->TerminalAU : 0);
            EXPECT_EQ(v::vrna_en_stack(t1, t2, P.get()), stack);
            EXPECT_EQ(v::vrna_en_stack(t1, t2, S.get()), stack + S->SaltStack);
            EXPECT_EQ(v::vrna_en_bulge(1, t1, t2, P.get()), P->bulge[1] + stack);
            EXPECT_EQ(v::vrna_en_bulge(7, t1, t2, P.get()), P->bulge[7] + ends);
            EXPECT_EQ(
                v::vrna_en_bulge(MAXLOOP + 12, t1, t2, P.get()),
                P->bulge[30] + static_cast<int>(P->lxc * std::log((MAXLOOP + 12) / 30.)) + ends);
            EXPECT_EQ(v::vrna_en_bulge(7, t1, t2, S.get()),
                      v::vrna_en_bulge(7, t1, t2, P.get()) + S->SaltLoop[9]);
            // noGUclosure forbids the bulge, not the stack
            EXPECT_EQ(v::vrna_en_stack(t1, t2, G.get()), stack);
            EXPECT_EQ(v::vrna_en_bulge(0, t1, t2, G.get()), stack);
            EXPECT_EQ(v::vrna_en_bulge(1, t1, t2, G.get()),
                      closed_by_gu(t1, t2) ? INF : P->bulge[1] + stack);
        }
}

// vrna_E_internal() is these three: the stack without unpaired nucleotides, the bulge with
// unpaired nucleotides on one side (either side, whatever the neighbours), otherwise the loop.
TEST(ViennaRNAEval, InternalIsStackBulgeOrInternal) {
    for (const int no_gu_closure : {0, 1})
        for (const double salt : {VRNA_MODEL_DEFAULT_SALT, 0.05}) {
            Params P = make_params(salt, no_gu_closure);
            for (unsigned int t1 = 1; t1 <= NBPAIRS; ++t1)
                for (unsigned int t2 = 1; t2 <= NBPAIRS; ++t2) {
                    ASSERT_EQ(v::vrna_E_internal(0, 0, t1, t2, 1, 2, 3, 4, P.get()),
                              v::vrna_en_stack(t1, t2, P.get()));
                    ASSERT_EQ(v::vrna_en_internal(0, 0, t1, t2, 4, 3, 2, 1, P.get()),
                              v::vrna_en_stack(t1, t2, P.get()));
                    for (unsigned int n = 1; n <= 40; ++n) {
                        const int bulge = v::vrna_en_bulge(n, t1, t2, P.get());
                        ASSERT_EQ(v::vrna_E_internal(n, 0, t1, t2, 1, 2, 3, 4, P.get()), bulge);
                        ASSERT_EQ(v::vrna_E_internal(0, n, t1, t2, 4, 3, 2, 1, P.get()), bulge);
                        ASSERT_EQ(v::vrna_en_internal(n, 0, t1, t2, 0, 0, 0, 0, P.get()), bulge);
                        ASSERT_EQ(v::vrna_en_internal(0, n, t1, t2, 2, 2, 2, 2, P.get()), bulge);
                    }
                    for (unsigned int n1 = 1; n1 <= 33; n1 += (n1 < 4 ? 1 : 7))
                        for (unsigned int n2 = 1; n2 <= 33; n2 += (n2 < 4 ? 1 : 7))
                            for (unsigned int a = 0; a <= 4; ++a)
                                for (unsigned int b = 0; b <= 4; b += 2)
                                    ASSERT_EQ(
                                        v::vrna_en_internal(n1, n2, t1, t2, a, b, 4 - a, 3,
                                                            P.get()),
                                        v::vrna_E_internal(n1, n2, t1, t2, static_cast<int>(a),
                                                           static_cast<int>(b),
                                                           static_cast<int>(4 - a), 3, P.get()))
                                        << n1 << "x" << n2 << " types " << t1 << "," << t2;
                }
        }
}

TEST(ViennaRNAEval, NullParametersGiveINF) {
    EXPECT_EQ(v::vrna_E_internal(2, 3, CG, GC, 1, 2, 3, 4, nullptr), INF);
    EXPECT_EQ(v::vrna_en_internal(2, 3, CG, GC, 1, 2, 3, 4, nullptr), INF);
    EXPECT_EQ(v::vrna_en_bulge(3, CG, GC, nullptr), INF);
    EXPECT_EQ(v::vrna_en_stack(CG, GC, nullptr), INF);
    EXPECT_EQ(v::vrna_E_multibranch_stem(CG, 2, 3, nullptr), INF);
    EXPECT_EQ(v::vrna_E_hairpin(5, CG, 1, 2, "CAAAAAG", nullptr), INF);
}
