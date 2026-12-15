
#include "CaloCell/CaloDetDescriptor.h"
#include "AnomalyGenerator.h"
#include "CellRandom.h"
#include "EventInfo/EventInfoContainer.h"
#include "EventInfo/EventInfoConverter.h"
#include <cmath>
#include <random>

using namespace Gaugi;

namespace {
  // Stride of the per sample parameters (5 samples in LAr, 7 in Tile)
  const unsigned MaxSamples = 7;
  // Random streams. Zero is used by the PulseGenerator.
  const uint64_t CellStream   = 1000;
  const uint64_t CommonStream = 2000;
}


/**
 * @class AnomalyGenerator
 * @brief Tool to inject anomalies and defects into the calorimeter simulation.
 * 
 * Each block of the configuration has a list of cells, a range of event numbers
 * and an anomaly type. It runs after the PulseGenerator and before the
 * OptimalFilter, so energy and time always reflect the modified pulse. With s[i]
 * the samples (signal + nominal noise) and sigma the nominal noise of the cell:
 * 
 * - Dead / DeadModule: s[i] = 0.
 * - Noise: s[i] += factor * sigma * g[i], independent for each cell. The total
 *   noise is sigma * sqrt(1 + factor^2). With Probability < 1 only a random
 *   fraction of the (cell, event) pairs is affected, which gives long tails.
 * - CoherentNoise: s[i] += factor * sigma * ( sqrt(rho)*c[i] + sqrt(1-rho)*g[i] ),
 *   where c[i] is common to all cells of the block in the event. With
 *   Probability < 1 only a random fraction of the events has the burst.
 * - Distortion: s[i] = gain[i] * s[i] + offset[i]. An uniform offset is a
 *   pedestal shift (in MeV).
 * - HVDrop: only the ionization signal is multiplied by a gain, which goes
 *   linearly from SignalGain to SignalGainEnd along the event range. The
 *   electronic noise is not changed.
 * 
 * The truth energy (edep) and sigma are never changed, and the affected cells are
 * flagged as anomalous. If a cell belongs to more than one active block, only the
 * first one is applied.
 * 
 * Properties:
 * - AnomalyType: Type of each block (see the AnomalyType enum).
 * - Cells: List of cell hashes (or module ids for DeadModule) of each block.
 * - EventNumberRange: Range of event numbers where the anomaly is active.
 * - NoiseMean/Std: Nominal noise of this sampling.
 * - Seed: If not zero, the anomalies are reproducible.
 */
AnomalyGenerator::AnomalyGenerator( std::string name ) : 
  IMsgService(name),
  AlgTool()
{
  declareProperty( "AnomalyType"      , m_type={}               );
  declareProperty( "Cells"            , m_cells={}              );
  declareProperty( "EventNumberRange" , m_eventNumberRange={}   );
  declareProperty( "NoiseMean"        , m_noiseMean=0           );
  declareProperty( "NoiseStd"         , m_noiseStd=0            );
  declareProperty( "NoiseStdFactor"   , m_noiseStdFactor={}     );
  declareProperty( "Probability"      , m_probability={}        );
  declareProperty( "Correlation"      , m_correlation={}        );
  declareProperty( "SignalGain"       , m_signalGain={}         );
  declareProperty( "SignalGainEnd"    , m_signalGainEnd={}      );
  declareProperty( "SampleGain"       , m_sampleGain={}         );
  declareProperty( "SampleOffset"     , m_sampleOffset={}       );
  declareProperty( "SampleSize"       , m_sampleSize={}         );
  declareProperty( "Seed"             , m_seed=0                );
  declareProperty( "InputEventKey"    , m_inputEventKey="EventInfo" );
  declareProperty( "OutputLevel"      , m_outputLevel=1         );
}

//!=====================================================================

AnomalyGenerator::~AnomalyGenerator()
{;}

//!=====================================================================

StatusCode AnomalyGenerator::initialize()
{
  setMsgLevel( (MSG::Level)m_outputLevel );

  const auto nblocks = m_type.size();
  if ( m_cells.size()          != nblocks || m_eventNumberRange.size() != nblocks ||
       m_noiseStdFactor.size() != nblocks || m_probability.size()      != nblocks ||
       m_correlation.size()    != nblocks || m_signalGain.size()       != nblocks ||
       m_signalGainEnd.size()  != nblocks || m_sampleSize.size()       != nblocks ||
       m_sampleGain.size()     != nblocks*MaxSamples || m_sampleOffset.size() != nblocks*MaxSamples )
  {
    MSG_FATAL( "All anomaly properties must have one entry per block." );
    return StatusCode::FAILURE;
  }

  m_cellSet.clear();
  for ( const auto &cells : m_cells )
    m_cellSet.emplace_back( cells.begin(), cells.end() );

  MSG_INFO( "artificial anomalies will be applied to some cell signals (" << nblocks << " blocks)" );
  return StatusCode::SUCCESS;
}

//!=====================================================================

StatusCode AnomalyGenerator::finalize()
{
  return StatusCode::SUCCESS;
}

//!=====================================================================

/**
 * @brief Executes the anomaly injection.
 * 
 * Checks if the current event number and cell hash match any of the configured
 * blocks, and applies the first one that matches.
 * 
 * @param ctx EventContext.
 * @param edm Pointer to the xAOD::CaloDetDescriptor (cell).
 */
StatusCode AnomalyGenerator::execute( SG::EventContext &ctx, Gaugi::EDM *edm ) const
{
  auto *cell = static_cast<xAOD::CaloDetDescriptor*>(edm);

  SG::ReadHandle<xAOD::EventInfoContainer> event(m_inputEventKey, ctx);
  if( !event.isValid() ){
    MSG_FATAL( "It's not possible to read the xAOD::EventInfoContainer from this Context" );
  }
  const auto evt = (**event.ptr()).front();
  const int eventNumber = evt->eventNumber();
  const int runNumber   = evt->runNumber();

  for (std::size_t block = 0; block < m_type.size(); ++block ){

    const int first = m_eventNumberRange[block][0];
    const int last  = m_eventNumberRange[block][1];
    if ( eventNumber < first || eventNumber > last ) continue;

    const unsigned long int id = m_type[block] == DeadModule ? cell->hash() / 10000000 : cell->hash();
    if ( !m_cellSet[block].count(id) ) continue;

    auto pulse = cell->pulse();
    const uint64_t seed = m_seed ? m_seed : CellRandom::processSeed();
    CellRandom rng( seed, runNumber, eventNumber, cell->hash(), CellStream + block );
    std::normal_distribution<float> gaus(0,1);
    std::uniform_real_distribution<float> uniform(0,1);
    bool applied = true;

    switch ( m_type[block] )
    {
      case DeadModule:
      case Dead:
        pulse.assign( pulse.size(), 0.0 );
        break;

      case Noise:
        applied = uniform(rng) < m_probability[block];
        if ( applied ){
          for ( auto &value : pulse )
            value += m_noiseMean + m_noiseStdFactor[block]*m_noiseStd*gaus(rng);
        }
        break;

      case CoherentNoise:
      {
        // Same sequence for all cells of this block, whatever the sampling
        CellRandom common( seed, runNumber, eventNumber, 0, CommonStream + block );
        applied = uniform(common) < m_probability[block];
        if ( applied ){
          std::normal_distribution<float> commonGaus(0,1);
          const float wc = std::sqrt( m_correlation[block] );
          const float wi = std::sqrt( 1 - m_correlation[block] );
          for ( auto &value : pulse ){
            const float c = commonGaus(common);
            value += m_noiseMean + m_noiseStdFactor[block]*m_noiseStd*( wc*c + wi*gaus(rng) );
          }
        }
        break;
      }

      case Distortion:
      {
        if ( pulse.size() > MaxSamples || ( m_sampleSize[block] && m_sampleSize[block] != (int)pulse.size() ) ){
          MSG_ERROR( "Distortion with " << m_sampleSize[block] << " samples, but cell " << cell->hash()
                     << " has " << pulse.size() << ". Use one block per number of samples." );
          return StatusCode::FAILURE;
        }
        for ( std::size_t i=0; i < pulse.size(); ++i )
          pulse[i] = m_sampleGain[block*MaxSamples+i]*pulse[i] + m_sampleOffset[block*MaxSamples+i];
        break;
      }

      case HVDrop:
      {
        const float x    = last > first ? float(eventNumber-first)/float(last-first) : 0;
        const float gain = m_signalGain[block] + x*( m_signalGainEnd[block] - m_signalGain[block] );
        // The pulse of each bunch crossing has no noise
        for ( int bcid = cell->bcid_start(); bcid <= cell->bcid_end(); ++bcid ){
          const auto signal = cell->pulse(bcid);
          for ( std::size_t i=0; i < pulse.size(); ++i )
            pulse[i] += (gain-1)*signal[i];
        }
        break;
      }

      default:
        MSG_ERROR( "Anomaly type not supported: " << m_type[block] );
        return StatusCode::FAILURE;
    }

    if ( applied ){
      MSG_DEBUG( "event " << eventNumber << ": anomaly type " << m_type[block] << " applied to cell " << cell->hash() );
      cell->setPulse( pulse );
      cell->setAnomalous( true );
    }
    break; // only one anomaly per cell

  }// Loop over blocks
  
  return StatusCode::SUCCESS;
}
