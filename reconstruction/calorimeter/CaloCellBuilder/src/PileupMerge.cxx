

#include "PileupMerge.h"
#include "GaugiKernel/Timer.h"
#include "CaloHit/CaloHitConverter.h"
#include "EventInfo/EventInfoConverter.h"
#include "TTree.h"
#include "CellRandom.h"
#include "TChain.h"
#include <omp.h>
#include <stdexcept> 

using namespace SG;
using namespace Gaugi;



/**
 * @class PileupMerge
 * @brief Merges pileup events (minbias) into the signal event.
 * 
 * This algorithm simulates the effect of high-luminosity pileup by overlaying
 * hits from pre-generated minimum bias events onto the current signal event.
 * It handles the time window (bunch crossings) and uses Poisson statistics
 * to determine the number of pileup interactions per bunch crossing.
 * 
 * Properties:
 * - PileupAvg: Average number of pileup interactions (mu).
 * - PileupSigma: Fluctuations in mu.
 * - BunchIdStart/End: Time window in bunch crossings (-20 to 20 usually).
 */
PileupMerge::PileupMerge( std::string name ) : 
  IMsgService(name),
  Algorithm(),
  m_rng(128)
{
  declareProperty( "InputHitsKey"        , m_inputHitsKey="Hits"                 );
  declareProperty( "OutputHitsKey"       , m_outputHitsKey="Hits_Merged"         );
  declareProperty( "InputEventKey"       , m_inputEventKey="EventInfo"           );
  declareProperty( "OutputEventKey"      , m_outputEventKey="EventInfo_Merged"   );
  declareProperty( "OutputLevel"         , m_outputLevel=1                       );
  declareProperty( "PileupAvg"           , m_pileupAvg=0                         );
  declareProperty( "PileupSigma"         , m_pileupSigma=0                       );
  declareProperty( "TruncMu"             , m_trunc_mu = 1000                     );
  declareProperty( "MergeMaxRetry"       , m_maxRetry=10                         );
  declareProperty( "MixBunchCrossings"   , m_mixBunchCrossings=false             );
  declareProperty( "CacheSize"           , m_cacheSize=0                         );
  declareProperty( "Seed"                , m_seed=0                              );
  declareProperty( "BunchIdStart"        , m_bcid_start=-21                      );
  declareProperty( "BunchIdEnd"          , m_bcid_end=4                          );
  declareProperty( "NtupleName"          , m_ntupleName="CollectionTree"         );
  declareProperty( "LowPileupInputFiles" , m_lowPileupInputFiles={}              );
  declareProperty( "HighPileupInputFiles", m_highPileupInputFiles={}             );
}

//!=====================================================================

PileupMerge::~PileupMerge()
{}

//!=====================================================================

StatusCode PileupMerge::initialize()
{
  CHECK_INIT();
  setMsgLevel(m_outputLevel);
  m_rng.SetSeed(m_seed);
  return StatusCode::SUCCESS;
}

//!=====================================================================

StatusCode PileupMerge::finalize()
{
  return StatusCode::SUCCESS;
}

//!=====================================================================


StatusCode PileupMerge::bookHistograms( EventContext &ctx ) const
{
  Read(ctx, m_lowPileupInputFiles , "low_minbias" );
  Read(ctx, m_highPileupInputFiles, "high_minbias");



  MSG_INFO( "Link all branches..." );
  auto store = ctx.getStoreGateSvc();


  return StatusCode::SUCCESS;
}

//!=====================================================================

StatusCode PileupMerge::pre_execute( EventContext &/*ctx*/ ) const
{
  return StatusCode::SUCCESS;
}

//!=====================================================================

StatusCode PileupMerge::execute( EventContext &/*ctx*/, const G4Step * /*step*/ ) const
{
  return StatusCode::SUCCESS;
}

//!=====================================================================

StatusCode PileupMerge::execute( EventContext &ctx, int /*evt*/ ) const
{
  return post_execute(ctx);
}

//!=====================================================================
/**
 * @brief Executes the pileup merging process.
 * 
 * 1. Reads the signal event hits.
 * 2. Attempts to merge the pileup hits (with retries in case of I/O errors).
 * 3. Saves the merged hit container and updated EventInfo (with new avgMu).
 */
StatusCode PileupMerge::post_execute( EventContext &ctx ) const
{


  Timer timer;
  timer.start();

  SG::ReadHandle<xAOD::CaloHitContainer> container(m_inputHitsKey, ctx);
  if( !container.isValid() )
  {
    MSG_FATAL("It's not possible to read the xAOD::CaloHitContainer from this Contaxt using this key " << m_inputHitsKey );
  }

  // With Seed != 0 the generator is seeded again for each event, from (Seed, run, event),
  // so the pileup added to an event does not depend on the other events of the job.
  // Any event can then be produced again alone, with the same minimum bias files.
  UInt_t event_seed = 0;
  if ( m_seed != 0 ){
    SG::ReadHandle<xAOD::EventInfoContainer> event(m_inputEventKey, ctx);
    if( !event.isValid() ){
      MSG_FATAL( "It's not possible to read the xAOD::EventInfoContainer from this Context" );
    }
    auto info = (**event.ptr()).front();
    CellRandom r( (uint64_t)m_seed, info->runNumber(), info->eventNumber(), 0, 1 );
    event_seed = (UInt_t)( r() >> 32 );
    if ( event_seed == 0 ) event_seed = 1; // zero would mean a random seed in TRandom3
  }

  std::vector<xAOD::CaloHit*> vec_hits;
  unsigned retry=0;
  bool ok(false);
  float nPileupMean(0);

  // NOTE: For somereason i got many unzip errors when running a lot of get entry. In order
  // to avoid lose the event, we implement a retry mechanims with a try-catch to repeat the 
  // merge procedure in case of failure.
  while ( (retry < m_maxRetry) )
  {
    try{
      MSG_INFO("Processing retry "<< retry);
      if ( m_seed != 0 ) m_rng.SetSeed( event_seed );
      MSG_INFO("Allocoate unconst hits...");
      allocate( container, vec_hits );
      MSG_INFO("Merging...")
      nPileupMean = merge(ctx, vec_hits);
      MSG_INFO("Pileup mean: "<< nPileupMean)
      break;
    }catch (const std::runtime_error& e) {
        std::cerr << "Caught an exception: " << e.what() << std::endl;
        retry++;
        MSG_INFO("Deallocating hits...");
        deallocate( vec_hits );
    }
  }

  MSG_INFO("Number of retries: "<<retry);
  
  bool save = retry<m_maxRetry?true:false;

  if (save){

    MSG_INFO( "Writing new container hits...");
    {
      SG::WriteHandle<xAOD::CaloHitContainer> hits(m_outputHitsKey, ctx);
      hits.record( std::unique_ptr<xAOD::CaloHitContainer>(new xAOD::CaloHitContainer()) );
      for (auto hit : vec_hits)
      {
        hits->push_back(hit);
      }
    }

    MSG_INFO( "Writing new container event info...");
    {
      MSG_INFO("Avgmu: " << nPileupMean);
      SG::ReadHandle<xAOD::EventInfoContainer> event(m_inputEventKey, ctx);
      if( !event.isValid() ){
        MSG_FATAL( "It's not possible to read the xAOD::EventInfoContainer from this Context" );
      }
      // get the old ones
      auto const_evt = (**event.ptr()).front();
      SG::WriteHandle<xAOD::EventInfoContainer> output_events(m_outputEventKey, ctx);
      output_events.record( std::unique_ptr<xAOD::EventInfoContainer>(new xAOD::EventInfoContainer()) );
      auto evt = new xAOD::EventInfo();
      evt->setAvgmu(nPileupMean);
      evt->setEventNumber( const_evt->eventNumber() );
      evt->setRunNumber( const_evt->runNumber() );
      evt->setTotalEnergy( const_evt->totalEnergy()) ;
      output_events->push_back(evt);
    }
  }else{
    MSG_WARNING("Its not possible to save this event because of a merge problem!");
  }

  timer.stop();
  MSG_INFO("Event merged in " << timer.resume() << " seconds.");  
  return StatusCode::SUCCESS;
}

//!=====================================================================


/**
 * @brief Helper function to perform the actual merging.
 * 
 * Iterates through bunch crossings (BCID) from start to end.
 * For each BCID, it determines the number of pileup interactions (Poisson)
 * and randomly selects events from the low/high pileup input files/trees.
 * It then reads the hits from those events and adds their energy to the
 * corresponding signal hits.
 * 
 * @return The average number of pileup interactions added per bunch crossing.
 */
float PileupMerge::merge( EventContext &ctx, std::vector<xAOD::CaloHit*> &vec_hits ) const{

  MSG_INFO( "Link all branches..." );
  auto store = ctx.getStoreGateSvc();

  auto tree_low_pileup = ((TChain*)store->decorator("low_minbias"));
  tree_low_pileup->SetBranchStatus("*",0);
  tree_low_pileup->SetBranchStatus(("CaloHitContainer_"+m_inputHitsKey+".edep").c_str(), 1);
  //tree_low_pileup->SetBranchStatus(("CaloHitContainer_"+m_inputHitsKey+".tof").c_str(), 1);
  tree_low_pileup->SetBranchStatus(("CaloHitContainer_"+m_inputHitsKey+".bcid_start").c_str(), 1);
  tree_low_pileup->SetBranchStatus(("CaloHitContainer_"+m_inputHitsKey+".bcid_end").c_str(), 1);
  tree_low_pileup->SetBranchStatus(("CaloHitContainer_"+m_inputHitsKey+".hash").c_str(), 1);
  tree_low_pileup->SetBranchStatus(("EventInfoContainer_"+m_inputEventKey+".avgmu").c_str(), 1);
  



  std::vector<xAOD::CaloHit_t> *collection_hits_low_pileup=nullptr;
  InitBranch( tree_low_pileup,  ("CaloHitContainer_"+m_inputHitsKey).c_str(), &collection_hits_low_pileup );
  std::vector<xAOD::EventInfo_t> *collection_events_low_pileup=nullptr;
  InitBranch( tree_low_pileup,  ("EventInfoContainer_"+m_inputEventKey).c_str(), &collection_events_low_pileup );

  auto tree_high_pileup = ((TChain*)store->decorator("high_minbias"));
  tree_high_pileup->SetBranchStatus("*",0);
  tree_high_pileup->SetBranchStatus(("CaloHitContainer_"+m_inputHitsKey+".edep").c_str(), 1);
  //tree_high_pileup->SetBranchStatus(("CaloHitContainer_"+m_inputHitsKey+".tof").c_str(), 1);
  tree_high_pileup->SetBranchStatus(("CaloHitContainer_"+m_inputHitsKey+".bcid_start").c_str(), 1);
  tree_high_pileup->SetBranchStatus(("CaloHitContainer_"+m_inputHitsKey+".bcid_end").c_str(), 1);
  tree_high_pileup->SetBranchStatus(("CaloHitContainer_"+m_inputHitsKey+".hash").c_str(), 1);
  tree_high_pileup->SetBranchStatus(("EventInfoContainer_"+m_inputEventKey+".avgmu").c_str(), 1);





  std::vector<xAOD::CaloHit_t> *collection_hits_high_pileup=nullptr;
  InitBranch( tree_high_pileup,  ("CaloHitContainer_"+m_inputHitsKey).c_str(), &collection_hits_high_pileup );
  std::vector<xAOD::EventInfo_t> *collection_events_high_pileup=nullptr;
  InitBranch( tree_high_pileup,  ("EventInfoContainer_"+m_inputEventKey).c_str(), &collection_events_high_pileup );

  if (tree_high_pileup->GetEntry( 0 ) < 0){
    MSG_FATAL("Not possible to read this event. repeat...");
  }

  float nHighPileup = collection_events_high_pileup->at(0).avgmu;
  // number of bunch crossings in the window (both ends included)
  const int nWin = m_bcid_end - m_bcid_start + 1;
  std::map<unsigned long int, int > hit_map;

  for (unsigned int idx=0; idx<(*collection_hits_high_pileup).size(); idx++ )
  {
    auto hit_t = (*collection_hits_high_pileup).at(idx);
    hit_map.insert( std::make_pair(hit_t.hash, idx) );
  }

  // Position of each signal hit in the pileup containers (-1 if it is not there).
  // NOTE: as before, it assumes that all pileup files have the hits in the same order.
  std::vector<int> pileup_index;
  pileup_index.reserve( vec_hits.size() );
  for (auto hit_main : vec_hits)
  {
    auto it = hit_map.find( hit_main->hash() );
    pileup_index.push_back( it == hit_map.end() ? -1 : it->second );
  }

  std::vector<xAOD::CaloHit_t>   *collection_hits=nullptr;
  std::vector<xAOD::EventInfo_t> *collection_events=nullptr;
  TTree *tree=nullptr;

  int nPileUpMean(0);
  int pileupAvg = (int)m_rng.Gaus( m_pileupAvg, m_pileupSigma);

  MSG_INFO("Merging with Pileup Avg: "<< pileupAvg);

  int eventNumber=-1;

  for ( int bcid = m_bcid_start;  bcid <= m_bcid_end; ++bcid){

    int nPileup = poisson(pileupAvg);
    int kPileup=nPileup;
    nPileUpMean+=nPileup;

    while (kPileup>0)
    {
      tree                 = kPileup>nHighPileup? tree_high_pileup                 : tree_low_pileup;
      collection_hits      = kPileup>nHighPileup? collection_hits_high_pileup      : collection_hits_low_pileup;
      collection_events    = kPileup>nHighPileup? collection_events_high_pileup    : collection_events_low_pileup;
  


      if (eventNumber > (tree->GetEntries()-1)){
        eventNumber=-1;
      }

      if (eventNumber<0){
        eventNumber = m_rng.Integer(tree->GetEntries());
      }
      
      MSG_DEBUG("Reading event " << eventNumber);
   

      // Energies of the pileup event, read from the file or from the cache
      const PileupEvent *pileup_event = nullptr;
      PileupEvent local;
      const auto key = std::make_pair( (const void*)tree, (long long)eventNumber );
      auto cached = m_cache.find( key );
      if ( cached != m_cache.end() ){
        pileup_event = &cached->second;
      }else{
        if (tree->GetEntry( eventNumber ) <= 0){
          MSG_FATAL("Not possible to read this event. repeat...");
        }
        if (collection_events->empty()){
          MSG_FATAL("Collection hits is empty!");
        }
        if (collection_hits->empty()){
          MSG_FATAL("Collection hits is empty!");
        }
        local.avgmu = collection_events->at(0).avgmu;
        local.bcid_start.reserve( collection_hits->size() );
        local.offset.reserve( collection_hits->size()+1 );
        for ( const auto &hit_t : *collection_hits ){
          local.bcid_start.push_back( hit_t.bcid_start );
          local.offset.push_back( local.edep.size() );
          local.edep.insert( local.edep.end(), hit_t.edep.begin(), hit_t.edep.end() );
        }
        local.offset.push_back( local.edep.size() );
        if ( (int)m_cache.size() < m_cacheSize ){
          pileup_event = &m_cache.emplace( key, std::move(local) ).first->second;
        }else{
          pileup_event = &local;
        }
      }
      eventNumber++;
      kPileup -= pileup_event->avgmu;

      // Bunch crossing of the pileup event that is added to this one. All bunch crossings
      // of a minimum bias event are independent interactions, so with MixBunchCrossings
      // any of them can be used, which reduces the reuse of the same interaction.
      const int source = m_mixBunchCrossings ? m_bcid_start + (int)m_rng.Integer( m_bcid_end - m_bcid_start + 1 ) : bcid;

      for (std::size_t ihit = 0; ihit < vec_hits.size(); ++ihit)
      {
        const int idx = pileup_index[ihit];
        if ( idx < 0 ) continue;
        const int pos  = source - pileup_event->bcid_start[idx];
        const int size = pileup_event->offset[idx+1] - pileup_event->offset[idx];
        if ( pos >= 0 && pos < size )
          vec_hits[ihit]->edep( bcid, pileup_event->edep[ pileup_event->offset[idx] + pos ] );
      }
      MSG_DEBUG( "Merging a total of " << nPileup << " pileup into bunch-crossing " << bcid << ". Current pileup is " <<(nPileup - kPileup));  
    }// while
  }

  delete collection_hits;
  delete collection_events;
  return (float)nPileUpMean/nWin;
}

//!=====================================================================

void PileupMerge::allocate( SG::ReadHandle<xAOD::CaloHitContainer> &container , std::vector<xAOD::CaloHit*> &vec_hits ) const{

  MSG_INFO( "Convert hits to hash map with size " << container.ptr()->size() <<"...");
  for( const auto& const_hit : **container.ptr())
  {
    // Create the truth cell 
    auto hit = new xAOD::CaloHit( const_hit->eta(),
                                  const_hit->phi(),
                                  const_hit->deltaEta(),
                                  const_hit->deltaPhi(),
                                  const_hit->hash(),
                                  const_hit->sampling(),
                                  const_hit->detector(),
                                  const_hit->bc_duration(),
                                  const_hit->bcid_start(),
                                  const_hit->bcid_end()
                                  );



    for ( int bcid = hit->bcid_start();  bcid <= hit->bcid_end(); ++bcid )
    {
      hit->edep( bcid, const_hit->edep(bcid) ); // truth energy for each bunch crossing
    }
    vec_hits.push_back(hit);
  }
  
}

void PileupMerge::deallocate( std::vector<xAOD::CaloHit*> &vec_hits ) const{
  for (auto hit : vec_hits)
  {
    delete hit;
  }  
  vec_hits.clear();
}



//!=====================================================================

 StatusCode PileupMerge::fillHistograms( SG::EventContext &/*ctx*/ ) const
 {
    return StatusCode::SUCCESS;
 }

//!=====================================================================

template <class T>
TBranch* PileupMerge::InitBranch(TTree* fChain, std::string branch_name, T* param) const
{
  std::string bname = branch_name;
  if (fChain->GetAlias(bname.c_str()))
     bname = std::string(fChain->GetAlias(bname.c_str()));

  if (!fChain->FindBranch(bname.c_str()) ) {
    MSG_FATAL( "unknown branch " << bname );
  }
  fChain->SetBranchStatus(bname.c_str(), 1.);
  fChain->SetBranchAddress(bname.c_str(), param);
  MSG_INFO("branch aki = "<<fChain->GetBranch(bname.c_str()));

  return fChain->GetBranch(bname.c_str());  
}

//!=====================================================================

int PileupMerge::poisson(double nAvg) const
{
  // Random number.
  double rPoisson = m_rng.Uniform(0,1) * exp(nAvg);
  // Initialize.
  double rSum  = 0.;
  double rTerm = 1.;
  // Add to sum and check whether done.
  for (int i = 0; i < m_trunc_mu ; ) {
    rSum += rTerm;
    if (rSum > rPoisson) return i;
    // Evaluate next term.
    ++i;
    rTerm *= nAvg / i;
  }
  // Emergency return.
  return m_trunc_mu;
}

//!=====================================================================


void PileupMerge::Read( EventContext &ctx, const std::vector<std::string> &paths, std::string name ) const
{
  auto store = ctx.getStoreGateSvc();
  TChain *file = new TChain();
  for (auto path : paths){
    //MSG_INFO("Loading " << path << "...");
    file->Add((path+"/"+m_ntupleName).c_str());
  }
  store->decorate( name , file );
}
