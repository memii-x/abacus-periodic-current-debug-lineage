#ifndef MODULE_GINT_LOCAL_FIELD_WINDOW_H
#define MODULE_GINT_LOCAL_FIELD_WINDOW_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <new>
#include <vector>

namespace ModuleGint
{
// One solver owns the history. The force frame (or its exact replay)
// replaces the history, so a checkpoint never needs auxiliary matrices.
class LocalFieldWindow
{
  public:
    using Field = std::vector<double>;
    using Layout = std::vector<int>;

    void clear()
    {
        count_ = 0;
        next_ = -1;
        permit_ = false;
        layout_.clear();
        for (auto& x : values_) { x.clear(); }
    }

    void arrive(int step, bool boundary)
    {
        if (boundary || step != next_) { clear(); }
        // A rejected or abandoned step cannot donate its partial history.
        next_ = -1;
    }

    bool ready() const { return permit_ && count_ >= 2; }
    int size() const { return count_; }

    bool matches(const Layout& ids, std::size_t n) const
    {
        return count_ > 0 && ids == layout_ && values_[0].size() == n;
    }

    // A linear predictor needs two endpoints. With three, continue the
    // differences at the carrier frequency, just as in the charge seed.
    // This changes a copy of Vlocal, never S, kinetic energy or the gauge.
    bool estimate(double tone, Field& out) const
    {
        if (!ready() || !std::isfinite(tone) || out.size() != values_[0].size()) { return false; }
        const auto& x = values_[0];
        const auto& y = values_[1];
        const auto& z = count_ == 3 ? values_[2] : y;
        const double a = count_ == 3 ? tone : 1.0;
        for (std::size_t i = 0; i < out.size(); ++i)
        {
            out[i] = x[i] + a * (x[i] - y[i]) - (y[i] - z[i]);
            if (!std::isfinite(out[i])) { return false; }
        }
        return true;
    }

    // Call only after an accepted full map. Measure the spare margin in
    // the first substep. A later expensive or marginal step ends the trial.
    void accept(int step, bool permit, Layout& ids, Field& values)
    {
        if (!matches(ids, values.size())) { clear(); }
        layout_.swap(ids);
        values_[2].swap(values_[1]);
        values_[1].swap(values_[0]);
        values_[0].swap(values);
        count_ = std::min(3, count_ + 1);
        next_ = static_cast<long long>(step) + 1;
        permit_ = permit;
    }

    bool margin(bool first, int iterations, double residual, double threshold) const
    {
        return iterations == 2 && residual >= 0.0 && threshold > 0.0
            && (first ? 8.0 * residual < threshold : permit_ && 2.0 * residual < threshold);
    }

  private:
    std::array<Field, 3> values_;
    Layout layout_;
    int count_ = 0;
    long long next_ = -1;
    bool permit_ = false;
};

// This view belongs to one Hamiltonian build. A failed allocation or a
// changed image graph votes for the ordinary integration before any write.
class LocalFieldTrial
{
  public:
    LocalFieldTrial(LocalFieldWindow* history, bool request, double tone)
        : history_(history), request_(request), tone_(tone) {}

    bool used() const { return used_; }
    bool captured() const { return calls_ == 1 && captured_ && !used_; }

    template<class Bank>
    bool prepare(const Bank& bank)
    {
        ++calls_;
        if (calls_ != 1 || !history_ || !bank.get_wrapper() || !bank.get_nnr()) { return false; }
        try
        {
            ids_ = bank.get_ijr_info();
            for (std::size_t i = 0; i < bank.size_atom_pairs(); ++i)
            {
                const auto& pair = bank.get_atom_pair(static_cast<int>(i));
                ids_.push_back(pair.get_row_size());
                ids_.push_back(pair.get_col_size());
            }
            scratch_.resize(bank.get_nnr());
        }
        catch (const std::bad_alloc&)
        {
            scratch_.clear();
            return false;
        }
        return request_ && history_->matches(ids_, scratch_.size()) && history_->estimate(tone_, scratch_);
    }

    void apply(double* target)
    {
        for (std::size_t i = 0; i < scratch_.size(); ++i) { target[i] += scratch_[i]; }
        used_ = true;
    }

    void before(const double* target)
    {
        if (calls_ == 1 && !scratch_.empty()) { std::copy_n(target, scratch_.size(), scratch_.data()); }
    }

    void after(const double* target)
    {
        if (calls_ != 1 || scratch_.empty()) { return; }
        for (std::size_t i = 0; i < scratch_.size(); ++i)
        {
            scratch_[i] = target[i] - scratch_[i];
            if (!std::isfinite(scratch_[i])) { return; }
        }
        captured_ = true;
    }

    // Return vetoes for a single collective vote. A history of length
    // two and a history of length three use different coefficients.
    std::array<int, 3> vetoes(bool first, int iterations, double residual, double threshold) const
    {
        return {{!captured(), !history_ || !history_->matches(ids_, scratch_.size()),
                 !history_ || !history_->margin(first, iterations, residual, threshold)}};
    }

    void accept(int step, const std::array<int, 3>& veto)
    {
        if (!history_) { return; }
        if (veto[0] || veto[1]) { history_->clear(); }
        if (!veto[0]) { history_->accept(step, !veto[2], ids_, scratch_); }
    }

    static bool usable(double residual, double threshold)
    {
        // A trial far from convergence should not replace the time seed.
        return std::isfinite(residual) && residual > 0.0 && residual <= 8.0 * threshold;
    }

  private:
    LocalFieldWindow* history_;
    bool request_;
    double tone_;
    int calls_ = 0;
    bool used_ = false;
    bool captured_ = false;
    LocalFieldWindow::Field scratch_;
    LocalFieldWindow::Layout ids_;
};
} // namespace ModuleGint
#endif
