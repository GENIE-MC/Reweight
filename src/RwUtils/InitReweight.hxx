#include <filesystem>

namespace genie {
namespace rew {
namespace rwutils {
void InitGenieReweight(int argc, char **argv);
bool LoadDialsOverview();
bool LoadDialsOverview(std::filesystem::path filename);
} // namespace rwutils
} // namespace rew

} // namespace genie
