// The config reader (src/settings.cpp): "key value" lines, '#' starts a comment,
// the value is the rest of the line.
#include <gtest/gtest.h>

#include "settings.h"
#include "test_support.h"

using namespace bqs_test;

namespace {
fs::path write_config(const std::string& name, const std::string& text)
{
    const fs::path dir = fresh_dir("settings_" + name);
    write_text(dir / "config.dat", text);
    return dir / "config.dat";
}
}  // namespace

TEST(Settings, ReadsKeysAndTypes)
{
    const Settings s(write_config("types",
        "samples 250\n"
        "y_max 0.75\n"
        "mode ccakev2\n"
        "use_mub true\n"
        "use_muq 1\n"
        "use_mus FALSE\n"));
    EXPECT_EQ(s.get_int("samples"), 250);
    EXPECT_DOUBLE_EQ(s.get_double("y_max"), 0.75);
    EXPECT_EQ(s.get_string("mode"), "ccakev2");
    EXPECT_TRUE(s.get_bool("use_mub"));
    EXPECT_TRUE(s.get_bool("use_muq"));
    EXPECT_FALSE(s.get_bool("use_mus"));
}

TEST(Settings, CommentsAndBlankLines)
{
    const Settings s(write_config("comments",
        "# a comment line\n"
        "\n"
        "samples 10   # trailing comment\n"
        "   seed   7\n"
        "#samples 99\n"));
    EXPECT_EQ(s.get_int("samples"), 10);
    EXPECT_EQ(s.get_int("seed"), 7);
}

TEST(Settings, ValueIsTheRestOfTheLine)
{
    // paths may contain spaces; trailing blanks, tabs and a Windows CR are dropped
    const Settings s(write_config("spaces",
        "input_file /a path/with spaces/freeze_out.dat  \t\r\n"));
    EXPECT_EQ(s.get_string("input_file"), "/a path/with spaces/freeze_out.dat");
}

TEST(Settings, LastDuplicateWins)
{
    const Settings s(write_config("dup", "samples 1\nsamples 2\n"));
    EXPECT_EQ(s.get_int("samples"), 2);
}

TEST(Settings, KeyWithoutValueIsAbsent)
{
    const Settings s(write_config("novalue", "samples\nseed 3\n"));
    EXPECT_FALSE(s.has_key("samples"));
    EXPECT_TRUE(s.has_key("seed"));
}

TEST(Settings, MissingKeyThrowsWithItsName)
{
    const Settings s(write_config("missing", "seed 3\n"));
    try {
        s.get_string("samples");
        FAIL() << "no exception";
    } catch (const std::runtime_error& e) {
        EXPECT_NE(std::string(e.what()).find("samples"), std::string::npos) << e.what();
    }
}

TEST(Settings, MissingFileThrows)
{
    EXPECT_THROW(Settings("/nonexistent/config.dat"), std::runtime_error);
}

TEST(Settings, NonNumericValueThrows)
{
    const Settings s(write_config("nonnumeric", "samples many\n"));
    EXPECT_THROW(s.get_int("samples"), std::invalid_argument);
    EXPECT_THROW(s.get_double("samples"), std::invalid_argument);
}
