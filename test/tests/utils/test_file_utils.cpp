#include "helpers/files.hpp"

#include <gtest/gtest.h>
#include <utils/FileUtils.hpp>

#include <algorithm>
#include <fstream>
#include <string>
#include <vector>

using knotergy::FileUtils;

namespace {

// Names as in params/RNAstructure. On Windows, a path that is read in the system's code page does
// not find them: most code pages have no Ψ.
TEST(FileUtils, PathsAreUTF8) {
    const std::string folder = knotergy_test::make_temp_dir() + "/m1Ψ";
    EXPECT_FALSE(FileUtils::file_exists(folder));
    EXPECT_TRUE(FileUtils::create_directory(folder));
    EXPECT_TRUE(FileUtils::is_directory(folder));
    EXPECT_FALSE(FileUtils::is_file(folder));

    const std::string file = FileUtils::join_path(folder, "é.txt");
    EXPECT_EQ(FileUtils::get_file_mtime(file), 0U);
    EXPECT_FALSE(FileUtils::open_input(file).is_open());
    FileUtils::open_output(file) << "a longer first line\n";
    FileUtils::open_output(file) << "37 °C\n";  // replaces it

    EXPECT_TRUE(FileUtils::is_file(file));
    EXPECT_FALSE(FileUtils::is_directory(file));
    EXPECT_GT(FileUtils::get_file_mtime(file), 0U);

    std::ifstream in = FileUtils::open_input(file);
    std::string line;
    EXPECT_TRUE(std::getline(in, line));
    EXPECT_EQ(line, "37 °C");
    EXPECT_FALSE(std::getline(in, line));
}

TEST(FileUtils, FilesInAFolder) {
    const std::string folder = knotergy_test::make_temp_dir();
    knotergy_test::write_text(folder + "/a.json", "{}");
    knotergy_test::make_dir(folder + "/Ψ");
    knotergy_test::write_text(folder + "/Ψ/b.json", "{}");

    const auto sorted = [](std::vector<std::string> names) {
        std::sort(names.begin(), names.end());
        return names;
    };
    using Names = std::vector<std::string>;
    EXPECT_EQ(FileUtils::get_files_in_dir(folder), Names{folder + "/a.json"});
    EXPECT_EQ(FileUtils::get_files_in_dir(folder + "/"), Names{folder + "/a.json"});
    EXPECT_EQ(sorted(FileUtils::get_files_in_dir(folder, true)),
              (Names{folder + "/a.json", folder + "/Ψ"}));
    EXPECT_EQ(sorted(FileUtils::get_files_in_dir(folder, false, true)),
              (Names{folder + "/a.json", folder + "/Ψ/b.json"}));
    EXPECT_ANY_THROW(static_cast<void>(FileUtils::get_files_in_dir(folder + "/missing")));
}

}  // namespace
