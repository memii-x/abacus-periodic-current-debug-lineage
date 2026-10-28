#include "td_field.h"

#include <utility>

namespace elecstate
{

bool TDFieldProfile::electric_field_jet(const TDFieldSample&, TDElectricFieldJet&) const
{
    return false;
}

double TDFieldSample::step_position() const
{
    return electronic_step + static_cast<double>(simpson_node) / subdivisions;
}

TDField::TDField(const int direction, std::unique_ptr<TDFieldProfile> profile, const int subdivisions)
    : direction_(direction), profile_(std::move(profile)), subdivisions_(subdivisions)
{
}

int TDField::direction() const
{
    return direction_;
}

int TDField::subdivisions() const
{
    return subdivisions_;
}

double TDField::electric_field(const TDFieldSample& sample) const
{
    return profile_->electric_field(sample);
}

bool TDField::electric_field_jet(const TDFieldSample& sample, TDElectricFieldJet& jet) const
{
    return profile_ && profile_->electric_field_jet(sample, jet);
}

} // namespace elecstate
