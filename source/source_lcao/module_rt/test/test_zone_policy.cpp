#include "zone_policy.h"

#include <cassert>
#include <stdexcept>

namespace
{
using namespace module_rt::zone_policy;

void expect_error(const int (&votes)[Count])
{
    try
    {
        select(votes);
    }
    catch (const std::invalid_argument&)
    {
        return;
    }
    assert(false);
}

void check_automatic()
{
    for (int ranks : {1, 2, 4, 7, 8, 10, 16})
    {
        int votes[Count] = {};
        votes[Automatic] = ranks;
        votes[Ordinary] = ranks;
        assert(select(votes).path == Path::Feedback);
        for (const auto missing : {TrialDensity, Conflict, Layout, Occupations})
        {
            votes[missing] = 1;
            const auto decision = select(votes);
            assert(decision.path == Path::Host);
            assert(decision.reason != Reason::None);
            assert(description(decision.reason)[0]);
            votes[missing] = 0;
        }
        votes[Ordinary] = 0;
        votes[Representatives] = ranks;
        assert(select(votes).reason == Reason::Frame);
        votes[Full] = 1;
        expect_error(votes);
    }
}

void check_manual()
{
    int votes[Count] = {};
    votes[Host] = 4;
    assert(select(votes).path == Path::Host);
    votes[Host] = 0;
    votes[Ordinary] = 4;
    votes[Check] = 4;
    assert(select(votes).path == Path::Check);
    votes[Check] = 0;
    votes[Feedback] = 4;
    assert(select(votes).path == Path::Feedback);
    votes[Invalid] = 1;
    expect_error(votes);
    votes[Invalid] = 0;
    votes[Automatic] = 1;
    expect_error(votes);
    votes[Automatic] = 0;
    votes[Host] = 1;
    expect_error(votes);
}
} // namespace

int main()
{
    check_automatic();
    check_manual();
    return 0;
}
