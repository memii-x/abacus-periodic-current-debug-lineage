#pragma once

#include <algorithm>
#include <cstddef>
#include <map>
#include <utility>
#include <vector>

namespace module_rt
{
// One ordered atom pair owns all of its local periodic images. Preserve
// their traversal order even when an image occurs more than once.
class PositionPairs
{
  public:
    struct Group
    {
        int row;
        int column;
        std::size_t work;
        std::vector<int> images;
    };

    void add(int row, int column, int image, int rows, int columns)
    {
        const auto key = std::make_pair(row, column);
        const auto entry = index_.emplace(key, groups_.size());
        if (entry.second) { groups_.push_back({row, column, 0, {}}); }
        auto& group = groups_[entry.first->second];
        group.images.push_back(image);
        group.work += std::size_t(rows) * columns;
    }

    std::vector<Group> take()
    {
        index_.clear();
        std::stable_sort(groups_.begin(), groups_.end(), [](const Group& a, const Group& b) {
            return a.work > b.work;
        });
        std::vector<Group> result;
        result.swap(groups_);
        return result;
    }

  private:
    std::map<std::pair<int, int>, std::size_t> index_;
    std::vector<Group> groups_;
};
} // namespace module_rt
