#include <gtest/gtest.h>
#include <io/input/CLIArgs.hpp>

#include <string>
#include <utility>

// DP09 is the only pseudoknot model that calculates anything. SK used to be accepted and ignored.
TEST(CLIArgs, ShapeKnotsModelIsAnErrorUntilItExists) {
    const auto parse = [](std::string model) {
        std::string program = "Knotergy";
        std::string option = "-PKM";
        char* argv[] = {program.data(), option.data(), model.data()};
        knotergy::CLIArgs args;
        testing::internal::CaptureStderr();
        const knotergy::ParseStatus status = knotergy::CLIArgs::parse(3, argv, args);
        const std::string error = testing::internal::GetCapturedStderr();
        EXPECT_EQ(args.pk_energy_model, knotergy::PKEnergyModel::DP09);
        return std::make_pair(status, error);
    };
    EXPECT_EQ(parse("DP09"), std::make_pair(knotergy::ParseStatus::Ok, std::string()));

    const auto [status, error] = parse("SK");
    EXPECT_EQ(status, knotergy::ParseStatus::ExitFailure);
    EXPECT_NE(error.find("SK is not implemented yet"), std::string::npos) << error;
}
