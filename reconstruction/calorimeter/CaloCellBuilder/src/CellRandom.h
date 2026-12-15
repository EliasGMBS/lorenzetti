#ifndef CellRandom_h
#define CellRandom_h

#include <cstdint>
#include <random>


/**
 * @class CellRandom
 * @brief Counter-like random engine (SplitMix64) seeded by event and cell.
 *
 * Each (seed, run, event, key, stream) has its own independent sequence, so the
 * numbers drawn for a cell do not depend on which other cells, events or jobs
 * were processed before. This makes two digitizations of the same HIT file
 * identical everywhere, except where the configuration is different.
 *
 * It can be used with the std distributions (e.g. std::normal_distribution).
 */
class CellRandom
{
  public:
    typedef uint64_t result_type;

    CellRandom( uint64_t seed, int run, int event, uint64_t key, uint64_t stream ) : m_state(seed)
    {
      for ( uint64_t word : { (uint64_t)(uint32_t)run, (uint64_t)(uint32_t)event, key, stream } )
        m_state = (*this)() ^ ( word * 0xD6E8FEB86659FD93ULL );
    }

    static constexpr result_type min(){ return 0; }
    static constexpr result_type max(){ return UINT64_MAX; }

    result_type operator()()
    {
      uint64_t z = ( m_state += 0x9E3779B97F4A7C15ULL );
      z = ( z ^ (z >> 30) ) * 0xBF58476D1CE4E5B9ULL;
      z = ( z ^ (z >> 27) ) * 0x94D049BB133111EBULL;
      return z ^ (z >> 31);
    }

    /** Seed to be used when the user does not ask for a reproducible job.
     *  It is drawn once per process and shared by all tools. **/
    static uint64_t processSeed()
    {
      static const uint64_t seed = ( (uint64_t)std::random_device{}() << 32 ) | std::random_device{}();
      return seed;
    }

  private:
    uint64_t m_state;
};

#endif
