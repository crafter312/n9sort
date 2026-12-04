#include <deque>
#include <stdexcept>
#include <vector>

#include <TCutG.h>
#include <TFile.h>
#include <TH2I.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>

#define rel 1
R__LOAD_LIBRARY(/home/Li6Webb/Desktop/9N/n9sort/build/libn9sort.so)

#include "../src/constants.h"
#include "../src/correl2.h"
#include "../src/solution.h"
#include "../src/wood.h"

/**
 * Run this from inside the main project's build directory with something
 * like `root -l -q "../macros/C10_2p2a_process.C+"`. This way, the various
 * library and ROOT dictionary files required for this to work are in the
 * current directory and can be loaded automatically.
 */

using namespace std;

void C10_2p2a_process() {

	// Read in file
	//TFile *file = TFile::Open("/data4/N9/mnt/analysis/e25001/rootout/sort_run16-54_noneighbors_hasCsITDCQDC_SiFBGates_CsIPSD_CsIrecal_-100tgatepsd.root");
	TFile *file = TFile::Open("/home/Li6Webb/Desktop/9N/n9sort/RootFiles/sort_run16-54_someneighbors_allCleanup_highEveto_10MeVfbdiff_Nmult.root");
	if (!file || file->IsZombie()) return;

	// Get TTree from file
	TTree *tree = (TTree*)file->Get("InvMass/10C/t_C10_2p2a");
	if (!tree) {
		file->Close();
		return;
	}

	// Classes for re-processing input data
	solution frag_sols[4]; // 2 p 2 a
	correl2 correl;
	
	// Per-telescope counters
	vector<size_t> multsP(4, 0);                // per-event per-telescope proton multiplicity
	vector<size_t> multsA(4, 0);                // per-event per-telescope alpha multiplicity
	vector<vector<int>> pIDs(4, vector<int>()); // track the CsI crystal IDs for protons in each telescope
	vector<vector<int>> aIDs(4, vector<int>()); // track the CsI crystal IDs for alphas in each telescope
	
	// Total counters
	vector<size_t> singleMults(4, 0); // per-telescope total count of events with only one particle in this telescope
	vector<size_t> multiMults(4, 0);  // per-telescope total count of events with multiple particles in this telescope

	double num8BeGated9B{0.};
	bool has8Be{false};
	size_t numSingleParticleTels{0};
	size_t numSingleCsIHitTels{0};
	double singleParticleTelsAvgCsIHits{0.};
	
	//// ROOT output
	TFile* ofile = new TFile("/data4/N9/mnt/analysis/e25001/rootout/C10_2p2a_processed_run16-54_someneighbors_allCleanup_highEveto_10MeVfbdiff_Nmult.root", "RECREATE");
	ofile->cd();

	// Make trees
	TH2I* p2_csicombos = new TH2I("p2_csicombos", "p2_csicombos", 7, 0, 7, 7, 0, 7);
	TH2I* a2_csicombos = new TH2I("a2_csicombos", "a2_csicombos", 7, 0, 7, 7, 0, 7);
	TDirectoryFile* dirInvMass = new TDirectoryFile("InvMass", "InvMass");
	TDirectory* dir10C = dirInvMass->mkdir("10C", "10C");
	dir10C->cd();
	TH1I* Be8_subevents = new TH1I("Be8_subevents_Erel", "Be8_subevents_Erel", 200, 0, 12);
	TH1I* B9_subevents = new TH1I("B9_subevents_Erel_8Begate", "B9_subevents_Erel_8Begate", 200, 0, 12);
	TH1I* C10_Ex_8BeVeto_singleonly = new TH1I("C10_Ex_8BeVeto_singleonly", "C10_Ex_8BeVeto_singleonly", 200, 0, 20);
	TH1I* C10_Ex_8BeVeto_multionly = new TH1I("C10_Ex_8BeVeto_multionly", "C10_Ex_8BeVeto_multionly", 200, 0, 20);

	// Wood class for tree output
	correl.zeroMask();
	correl.proton.mask[0] = 1;
	correl.proton.mask[1] = 1;
	correl.alpha.mask[0]  = 1;
	correl.alpha.mask[1]  = 1;
	wood C10_2p2a(correl, "t_C10_2p2a", dir10C, false);
	{
		TTree* tout = C10_2p2a.getTree();
		tout->Branch("num8BeGated9B", &num8BeGated9B);
		tout->Branch("has8Be", &has8Be);
	}

	// TTreeReader loop
	TTreeReader reader(tree);
	TTreeReaderValue<deque<wood::GobbiOut>> fragsRV(reader, "gobbiFrags");
	TTreeReaderArray<int> NfrontRV(reader, "Nfront");
	TTreeReaderArray<int> NbackRV(reader, "Nback");
	TTreeReaderArray<int> NcsiRV(reader, "Ncsi");
	TTreeReaderValue<double> Erel_10CRV(reader, "Erel");
	TTreeReaderValue<double> ExRV(reader, "Ex");
	TTreeReaderValue<double> VcmRV(reader, "Vcm");
	TTreeReaderValue<double> thetaCMRV(reader, "thetaCM");
	TTreeReaderValue<int> runnumRV(reader, "runnum");
	TTreeReaderValue<int> beamZRV(reader, "beamZ");
	deque<wood::GobbiOut> frags;
	double Erel_10C, Ex, Vcm, thetaCM;
	int runnum, beamZ;
	while (reader.Next()) {
		//cout << "NEW EVENT" << endl;

		for (size_t i = 0; i < 4; i++) {
			multsP[i] = 0;
			multsA[i] = 0;
			pIDs[i].clear();
			aIDs[i].clear();
		}
		correl.reset();
		
		// Determine the proton and alpha multiplicities in each telescope
		frags = *fragsRV;
		if (frags.size() != 4)
			throw runtime_error("10C->2p+2a event must have only 4 fragments!");
		for (size_t i = 0; i < frags.size(); i++) {
			wood::GobbiOut& frag = frags[i];
		
			// Particle types are ordered, so first two are protons and last two are alphas
			if (i < 2) {
				multsP[frag.itele]++;
				pIDs[frag.itele].push_back(frag.iCsI);
			}
			else {
				multsA[frag.itele]++;
				aIDs[frag.itele].push_back(frag.iCsI);
			}

			// Transfer input data back into solutions for re-processing
			solution* sol = &frag_sols[i];
			sol->reset();
			sol->Mvect[0]  = frag.M[0];
			sol->Mvect[1]  = frag.M[1];
			sol->Mvect[2]  = frag.M[2];
			sol->energyTot = frag.et;
			sol->Ekin      = frag.Ekin;
			sol->theta     = frag.theta;
			sol->phi       = frag.phi;
			sol->itele     = frag.itele;
			sol->iCsI      = frag.iCsI;
			sol->ifront    = frag.ifront;
			sol->iback     = frag.iback;
			sol->CsITime   = frag.CsITime;
			sol->time      = frag.time;
			sol->btime     = frag.btime;
			sol->timediff  = frag.timediff;
			sol->energyR   = frag.energyR;
			sol->denergyR  = frag.denergyR;
			sol->benergyR  = frag.benergyR;
			sol->energy    = frag.energy;
			sol->denergy   = frag.denergy;
			sol->benergy   = frag.benergy;
			sol->qdc       = frag.qdc;

			// Set mass value (total mass in MeV)
			// 3rd and 4th fragments (last two) should be alpha (heaviest),
			// and everything else should be protons
			sol->iZ = 1;
			sol->iA = 1;
			sol->mass = Mass_p;
			if ((i == 2) || (i == 3)) {
				sol->iZ = 2;
				sol->iA = 4;
				sol->mass = Mass_alpha;
			}

			// Now to load solutions into correl
			correl.load(sol);
		}
		
		// Add the per-telescope single and multi particle events to the total counters
		for (size_t i = 0; i < 4; i++) {
			if ((multsP[i] + multsA[i]) > 1) multiMults[i]++;
			else singleMults[i]++;
			
			if (multsP[i] == 2) p2_csicombos->Fill(pIDs[i][0], pIDs[i][1]);
			if (multsA[i] == 2) a2_csicombos->Fill(aIDs[i][0], aIDs[i][1]);
		}

		/******** RE-PROCESSING ********/
		// With all the solutions filled and loaded into correl,
		// can now perform calculations

		// First, reset the tree variables
		num8BeGated9B            = 0.;
		has8Be                   = false;

		// Then, retrieve other inputs
		Erel_10C = *Erel_10CRV;
		Ex       = *ExRV;
		Vcm      = *VcmRV;
		thetaCM  = *thetaCMRV;
		runnum   = *runnumRV;
		beamZ    = *beamZRV;

		// Check for 8Be (there is only one, should be very clear with no background)
		// 10C -> 8Be + 2p -> 2a + 2p (or thorugh 9B, ends in 8Be either way)
		correl.zeroMask();
		correl.alpha.mask[0] = 1;
		correl.alpha.mask[1] = 1;
		correl.makeArray(1);
		float Erel_8Be = correl.findErel();
		Be8_subevents->Fill(Erel_8Be);
		has8Be = (Erel_8Be > 0.f) && (Erel_8Be < .2f);

		// If contains 8Be subevent, reconstruct all 9B subevents
		// and fill 8Be gated or vetoed histograms
		if (has8Be) {

			// 9B subevents
			for (size_t i = 0; i < 4; i++) {
				correl.zeroMask();
				correl.proton.mask[i] = 1;
				correl.alpha.mask[0]  = 1;
				correl.alpha.mask[1]  = 1;
				correl.makeArray(1);
				float Erel_9B = correl.findErel();
				B9_subevents->Fill(Erel_9B);
				if ((Erel_9B > 0.f) && (Erel_9B < .5f))
					num8BeGated9B += 1.;
			}
		}
		else {
			bool hasTelSingleHit = true;
			for (size_t i = 0; i < 4; i++) {
				if ((multsP[i] + multsA[i]) == 1) {
					numSingleParticleTels++;
					if (NcsiRV[i] == 1) numSingleCsIHitTels++;
					singleParticleTelsAvgCsIHits = ((singleParticleTelsAvgCsIHits * (double)(numSingleParticleTels - 1)) + (double)NcsiRV[i]) / (double)numSingleParticleTels; // cumulative average
				}
				hasTelSingleHit = hasTelSingleHit && (NcsiRV[i] == 1.);
			}
			if (hasTelSingleHit)
				C10_Ex_8BeVeto_singleonly->Fill(Ex);
			else
				C10_Ex_8BeVeto_multionly->Fill(Ex);
		}

		// Handle final output
		correl.proton.mask[0] = 1;
		correl.proton.mask[1] = 1;
		correl.alpha.mask[0]  = 1;
		correl.alpha.mask[1]  = 1;
		correl.makeArray(1);
		correl.makeOutput(1, C10_2p2a);
		for (size_t i = 0; i < 4; i++) {
			C10_2p2a.FillGobbiExtra(i, NfrontRV[i], NbackRV[i], NcsiRV[i]);
		}
		C10_2p2a.Fill(Erel_10C, Ex, Vcm, thetaCM, runnum, beamZ);
	}
	
	cout << "=======================================================" << endl;
	for (size_t i = 0; i < 4; i++) {
		cout << "Telescope " << i << " statistics:" << endl;
		cout << "Single particle events: " << singleMults[i] << endl;
		cout << "Multi-particle events: " << multiMults[i] << endl;
		cout << "% Multi-particle events: " << (double)(multiMults[i]) / (double)(singleMults[i] + multiMults[i]) * 100. << endl;
	}
	cout << "=======================================================" << endl;
	cout << "# single particle telescopes: " << numSingleParticleTels << endl;
	cout << "single particle telescopes with 1 CsI: " << (double)numSingleCsIHitTels / (double)numSingleParticleTels * 100. << "%" << endl;
	cout << "avg. CsI hits per single particle telescope: " << singleParticleTelsAvgCsIHits << endl;
	cout << "=======================================================" << endl;

	ofile->Write();
	ofile->Close();
}
