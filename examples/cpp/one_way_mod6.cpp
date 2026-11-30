// Experimental one-way mod-6 sieve for primes and twin-prime pairs.
#include <primesieve/ctz.hpp>
#include <primesieve/popcnt.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

namespace {

using Index = std::uint64_t;
using Word = std::uint64_t;
constexpr Index word_bits = 64;
constexpr Index max_limit = 1'000'000'000;

Index lowest_set_bit(Word bits)
{
#if defined(ctz64)
    return ctz64(bits);
#elif defined(HAS_CTZ64)
    return primesieve::ctz64(bits);
#else
    Index index = 0;
    for (; (bits & 1) == 0; bits >>= 1)
        ++index;
    return index;
#endif
}

class Path {
public:
    explicit Path(Index size)
        : bits((size + word_bits - 1) / word_bits, ~Word{0}), size(size)
    {
        if (size % word_bits)
            bits.back() = (Word{1} << (size % word_bits)) - 1;
    }

    bool test(Index position) const
    {
        return (bits[position / word_bits] >> (position % word_bits)) & 1;
    }

    void mark(Index first, Index step)
    {
        if (first >= size)
            return;

        // A step smaller than one word hits several bits per word.
        // Combine those hits into a repeating sequence of word masks.
        if (step < word_bits && size - first >= word_bits * step) {
            std::array<Word, word_bits> masks{};
            const Index phase = first % word_bits;
            for (Index pos = phase % step; pos < step * word_bits; pos += step)
                masks[pos / word_bits] |= Word{1} << (pos % word_bits);

            Index word = first / word_bits;
            bits[word++] &= ~(masks[0] & (~Word{0} << phase));
            for (Index i = 1; i < step; ++i)
                bits[word++] &= ~masks[i];
            Word* data = bits.data();
            while (bits.size() - word >= step) {
                for (Index i = 0; i < step; ++i)
                    data[word + i] &= ~masks[i];
                word += step;
            }
            for (Index i = 0; word < bits.size(); ++i)
                data[word++] &= ~masks[i];
            return;
        }

        for (Index position = first; position < size; position += step)
            bits[position / word_bits] &= ~(Word{1} << (position % word_bits));
    }

    std::vector<Word> bits;
    Index size;
};

struct Counts {
    Index primes;
    Index twins;
    bool operator!=(const Counts& other) const
    {
        return primes != other.primes || twins != other.twins;
    }
};

Counts sieve(Index limit, const std::string& listing)
{
    Counts counts{Index(limit >= 2) + Index(limit >= 3), Index(limit >= 5)};
    if (listing == "primes") {
        if (limit >= 2)
            std::cout << "2\n";
        if (limit >= 3)
            std::cout << "3\n";
    } else if (listing == "twins" && limit >= 5) {
        std::cout << "3 5\n";
    }
    if (limit < 5)
        return counts;

    Path lower((limit + 1) / 6);
    Path upper((limit - 1) / 6);

    Index stage = 1;
    // Marking from a stage after the first word starts in a later word.
    // Scan the first word bit by bit because earlier hits can change it.
    const Index last_prime = std::max(limit / 7, Index{6 * word_bits - 1});
    for (; stage <= word_bits && stage <= lower.size; ++stage) {
        if (!lower.test(stage - 1))
            continue;
        const Index p = 6 * stage - 1;
        lower.mark(stage + p - 1, p);
        upper.mark((p * p - 1) / 6 - 1, p);
    }

    const Index last_stage = (last_prime + 1) / 6;
    for (Index word = 1; word * word_bits < last_stage; ++word) {
        Word candidates = lower.bits[word];
        const Index remaining = last_stage - word * word_bits;
        if (remaining < word_bits)
            candidates &= (Word{1} << remaining) - 1;
        while (candidates) {
            const Index index = word * word_bits + lowest_set_bit(candidates);
            const Index p = 6 * index + 5;
            lower.mark(index + p, p);
            // Large lower primes have no upper-path square in range.
            if (p * p <= limit)
                upper.mark((p * p - 1) / 6 - 1, p);
            candidates &= candidates - 1;
        }
    }

    for (Index stage = 1, p = 7; p * p <= limit; ++stage, p += 6) {
        if (upper.test(stage - 1))
            upper.mark((p * p - 1) / 6 - 1, p);
    }

    for (Index i = 0; i < upper.bits.size(); ++i) {
        const Word left = lower.bits[i];
        const Word right = upper.bits[i];
        counts.primes += popcnt64(left) + popcnt64(right);
        counts.twins += popcnt64(left & right);
    }
    if (lower.bits.size() > upper.bits.size())
        counts.primes += popcnt64(lower.bits.back());

    if (listing == "primes") {
        for (Index i = 0; i < lower.size; ++i) {
            if (lower.test(i))
                std::cout << 6 * i + 5 << '\n';
            if (i < upper.size && upper.test(i))
                std::cout << 6 * i + 7 << '\n';
        }
    } else if (listing == "twins") {
        for (Index i = 0; i < upper.bits.size(); ++i) {
            Word twins = lower.bits[i] & upper.bits[i];
            while (twins) {
                const Index position = i * word_bits + lowest_set_bit(twins);
                std::cout << 6 * position + 5 << ' ' << 6 * position + 7 << '\n';
                twins &= twins - 1;
            }
        }
    }
    return counts;
}

bool parseLimit(const std::string& input, Index& limit)
{
    if (input.empty())
        return false;
    for (char digit : input) {
        if (digit < '0' || digit > '9')
            return false;
        limit = limit * 10 + Index(digit - '0');
        if (limit > max_limit)
            return false;
    }
    return true;
}

void printCounts(const Counts& counts)
{
    std::cout << "Primes: " << counts.primes << '\n'
              << "Twin primes: " << counts.twins << '\n';
}

void printUsage(std::ostream& out)
{
    out << "Usage: one_way_mod6 <limit> [primes|twins|--benchmark]\n"
        << "The inclusive limit must be between 0 and 1000000000.\n"
        << "By default, print the count of primes and twin-prime pairs.\n";
}

} // namespace

int main(int argc, char** argv)
{
    std::ios::sync_with_stdio(false);
    if (argc == 2 && std::string(argv[1]) == "--help") {
        printUsage(std::cout);
        return 0;
    }

    Index limit = 0;
    const std::string mode = argc == 3 ? argv[2] : "";
    if (argc < 2 || argc > 3 || !parseLimit(argv[1], limit) ||
        (argc == 3 && mode != "primes" && mode != "twins" && mode != "--benchmark")) {
        printUsage(std::cerr);
        return 1;
    }

    if (mode.empty()) {
        printCounts(sieve(limit, mode));
        return std::cout ? 0 : 1;
    }
    if (mode != "--benchmark") {
        sieve(limit, mode);
        return std::cout ? 0 : 1;
    }

    std::array<double, 5> timings;
    Counts expected{};
    for (std::size_t run = 0; run < timings.size(); ++run) {
        const auto start = std::chrono::steady_clock::now();
        const Counts observed = sieve(limit, {});
        const auto stop = std::chrono::steady_clock::now();
        if (run && observed != expected) {
            std::cerr << "Counts differed between runs.\n";
            return 2;
        }
        expected = observed;
        timings[run] = std::chrono::duration<double>(stop - start).count();
    }
    std::sort(timings.begin(), timings.end());
    printCounts(expected);
    std::cout << "Median seconds (5 runs): " << timings[timings.size() / 2] << '\n';
    return std::cout ? 0 : 1;
}
