#ifndef UTILS_SHARED_COEFFS_H
#define UTILS_SHARED_COEFFS_H

#include <cassert>
#include <cstddef>
#include <memory>
#include <span>
#include <utility>
#include <vector>

namespace utils
{
  // Owning, zero-copy read-only view over a cached coefficient buffer.
  // Copying is O(1) (atomic refcount bump only, zero bytes copied, zero heap
  // allocations) and keeps the backing storage alive across concurrent cache
  // operations, clear(), and finalize().
  class SharedCoeffs
  {
  public:
    using container_type = std::vector<double>;
    using owner_type = std::shared_ptr<const container_type>;
    using value_type = double;
    using const_iterator = const double*;
    using iterator = const_iterator;
    using size_type = std::size_t;

  private:
    owner_type owner_;

  public:
    SharedCoeffs() = default;

    explicit SharedCoeffs(owner_type owner) noexcept
        : owner_(std::move(owner))
    { }

    explicit SharedCoeffs(container_type&& vec)
        : owner_(std::make_shared<const container_type>(std::move(vec)))
    { }

    const double* data() const noexcept
    {
      return owner_ ? owner_->data() : nullptr;
    }

    size_type size() const noexcept
    {
      return owner_ ? owner_->size() : 0;
    }

    bool empty() const noexcept { return size() == 0; }

    const_iterator begin() const noexcept { return data(); }
    const_iterator end() const noexcept { return data() + size(); }
    const_iterator cbegin() const noexcept { return begin(); }
    const_iterator cend() const noexcept { return end(); }

    const double& operator[](size_type i) const noexcept
    {
      assert(owner_ && i < owner_->size());
      return (*owner_)[i];
    }

    operator std::span<const double>() const noexcept
    {
      return {data(), size()};
    }

    // Legacy value-copy conversion for callers that store into std::vector<double>.
    operator container_type() const
    {
      return owner_ ? *owner_ : container_type{};
    }

    const owner_type& owner() const noexcept { return owner_; }
  };

} // namespace utils

#endif // UTILS_SHARED_COEFFS_H
