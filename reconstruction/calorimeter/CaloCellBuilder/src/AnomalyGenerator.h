#ifndef AnomalyGenerator_h
#define AnomalyGenerator_h

#include "GaugiKernel/StatusCode.h"
#include "GaugiKernel/AlgTool.h"
#include "GaugiKernel/EDM.h"
#include <unordered_set>


/**
 * @class AnomalyGenerator
 * @brief Tool to inject anomalies and defects into the calorimeter simulation.
 * 
 * This tool can simulate dead cells, extra noise (independent or coherent),
 * distorted pulses and high voltage drops, always on a list of cells and during
 * a range of events, to mimic realistic detector conditions.
 */
class AnomalyGenerator : public Gaugi::AlgTool
{

  public:

    /** Anomaly types. Keep in sync with python/AnomalyGenerator.py **/
    enum AnomalyType{
      DeadModule    = 0, // legacy: Cells holds module ids (hash/1e7), i.e. full samplings
      Dead          = 1, // Cells holds cell hashes
      Noise         = 2,
      CoherentNoise = 3,
      Distortion    = 4,
      HVDrop        = 5,
    };

    /** Constructor **/
    AnomalyGenerator( std::string name );
    virtual ~AnomalyGenerator();
    
    virtual StatusCode initialize() override;
    virtual StatusCode finalize() override;

    /**
     * @brief Apply anomalies to the current cell.
     * @param ctx Event context.
     * @param edm Pointer to the CaloDetDescriptor (cell).
     */
    virtual StatusCode execute( SG::EventContext &ctx, Gaugi::EDM *edm ) const override;


  private:

    float m_noiseMean;    
    float m_noiseStd;    
    int   m_seed;

    /* One entry per block (run) of the bad run list */
    std::vector<int> m_type;
    std::vector<std::vector<int>> m_cells;
    std::vector<std::vector<int>> m_eventNumberRange;
    std::vector<float> m_noiseStdFactor;
    std::vector<float> m_probability;
    std::vector<float> m_correlation;
    std::vector<float> m_signalGain;
    std::vector<float> m_signalGainEnd;
    /* Per sample parameters, MaxSamples values per block */
    std::vector<float> m_sampleGain;
    std::vector<float> m_sampleOffset;
    /* Number of samples given by the user, zero if the same value is used for all samples */
    std::vector<int>   m_sampleSize;

    /* Same as m_cells, for fast search */
    std::vector<std::unordered_set<unsigned long int>> m_cellSet;

    std::string m_inputEventKey;
    /*! Output level message */
    int m_outputLevel;
};

#endif
