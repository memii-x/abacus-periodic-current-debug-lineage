#include "../operator.h"
#include <gtest/gtest.h>
#include <memory>
#include <stdexcept>

namespace
{
using Kind = hamilt::calculation_type;
using Base = hamilt::Operator<double>;

class ObservedOperator : public Base
{
  public:
    ObservedOperator(const Kind kind, const int label, int* actions) : label_(label), actions_(actions)
    {
        this->cal_type = kind;
    }
    void init(const int) override { ++*actions_; }
    void act(const int, const int, const int, const double*, double*, const int, const bool) const override
    {
        ++*actions_;
    }
    int label() const { return label_; }
    void link_sub(ObservedOperator* node) { this->next_sub_op = node; }
  private:
    int label_;
    int* actions_;
};
}

TEST(OperatorProfile, EnumeratesAllSubnodesAndPreservesRepeatedAndUnknownTypes)
{
    int actions = 0;
    std::unique_ptr<ObservedOperator> root(new ObservedOperator(Kind::lcao_overlap, 0, &actions));
    root->add(new ObservedOperator(Kind::lcao_gint, 1, &actions));
    root->add(new ObservedOperator(Kind::lcao_fixed, 2, &actions));
    root->add(new ObservedOperator(Kind::lcao_gint, 3, &actions));
    const Kind unknown = static_cast<Kind>(777);
    root->add(new ObservedOperator(unknown, 4, &actions));
    const std::vector<Kind> expected{Kind::lcao_overlap, Kind::lcao_gint, Kind::lcao_gint, Kind::lcao_fixed, unknown};
    const Base& observed = *root;
    EXPECT_EQ(observed.calculation_types(), expected);
    std::vector<int> labels;
    observed.for_each_node([&labels](const Base& node) {
        labels.push_back(dynamic_cast<const ObservedOperator&>(node).label());
    });
    EXPECT_EQ(labels, (std::vector<int>{0, 1, 3, 2, 4}));
    EXPECT_EQ(actions, 0);
    EXPECT_EQ(observed.calculation_types(), expected);
}

TEST(OperatorProfile, RejectsMalformedGraphsBeforeAnyVisitorAndRecoversWithoutMutation)
{
    int actions = 0;
    ObservedOperator root(Kind::lcao_gint, 0, &actions);
    root.next_op = &root;
    int visits = 0;
    EXPECT_THROW(root.for_each_node([&visits](const Base&) { ++visits; }), std::invalid_argument);
    EXPECT_EQ(visits, 0);
    root.next_op = nullptr;
    root.link_sub(&root);
    EXPECT_THROW(root.calculation_types(), std::invalid_argument);
    root.link_sub(nullptr);
    const std::function<void(const Base&)> empty;
    EXPECT_THROW(root.for_each_node(empty), std::invalid_argument);
    const std::vector<Kind> expected{Kind::lcao_gint};
    EXPECT_EQ(root.calculation_types(), expected);
    EXPECT_THROW(root.for_each_node([](const Base&) { throw std::runtime_error("caller rejected"); }), std::runtime_error);
    EXPECT_EQ(root.calculation_types(), expected);
    EXPECT_EQ(actions, 0);
}

TEST(OperatorProfile, RejectsSharedSubnodeBeforeVisitorWithoutRepairingTheGraph)
{
    int actions = 0;
    ObservedOperator root(Kind::lcao_gint, 0, &actions);
    ObservedOperator* child = new ObservedOperator(Kind::lcao_fixed, 1, &actions);
    root.add(child);
    root.link_sub(child);
    int visits = 0;
    EXPECT_THROW(root.for_each_node([&visits](const Base&) { ++visits; }), std::invalid_argument);
    EXPECT_EQ(visits, 0);
    EXPECT_EQ(root.next_op, child);
    // Remove only the intentionally malformed alias before normal destruction.
    root.link_sub(nullptr);
    EXPECT_EQ(root.calculation_types(), (std::vector<Kind>{Kind::lcao_gint, Kind::lcao_fixed}));
    EXPECT_EQ(actions, 0);
}
