#include <algorithm>
#include <deque>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

#include <TFile.h>
#include <TH2I.h>
#include <TProfile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>

#define rel 1
R__LOAD_LIBRARY(libn9sort.so)

#include "../src/constants.h"
#include "../src/correl2.h"
#include "../src/solution.h"
#include "../src/wood.h"

/**
 * Run this from inside the main project's build directory with something
 * like `LD_LIBRARY_PATH=".:$LD_LIBRARY_PATH" root -l -q "../macros/C8_4pa_process.C+"`. This way, the various
 * library and ROOT dictionary files required for this to work are in the
 * current directory and can be loaded automatically. Compile using the +
 * at the end of the file name for ACLiC, otherwise it will error if used. 
 */

using namespace std;

void C8_4pa_process() {

	// Read in file
	//TFile *file = TFile::Open("/data4/N9/mnt/analysis/e25001/rootout/sort_run16-54_noneighbors_hasCsITDCQDC_SiFBGates_CsIPSD_CsIrecal_-100tgatepsd.root");
	TFile *file = TFile::Open("/home/Li6Webb/Desktop/9N/n9sort/RootFiles/sort_run16-54_someneighbors_allCleanup_highEveto_10MeVfbdiff_Nmult.root");
	if (!file || file->IsZombie()) return;

	// Get TTree from file
	TTree *tree = (TTree*)file->Get("InvMass/8C/t_C8_4pa");
	if (!tree) {
		file->Close();
		return;
	}
	const size_t numentries = tree->GetEntries();
	const size_t updateRate = 200;

	// Classes for re-processing input data
	solution frag_sols[5]; // 4 p 1 a
	correl2 correl;
	
	// Per-telescope counters
	vector<size_t> multsP(4, 0);                // per-event per-telescope proton multiplicity
	vector<size_t> multsA(4, 0);                // per-event per-telescope alpha multiplicity
	vector<vector<int>> pIDs(4, vector<int>()); // track the CsI crystal IDs for protons in each telescope
	vector<vector<int>> aIDs(4, vector<int>()); // track the CsI crystal IDs for alphas in each telescope
	
	// Total counters
	vector<size_t> singleMults(4, 0); // per-telescope total count of events with only one particle in this telescope
	vector<size_t> multiMults(4, 0);  // per-telescope total count of events with multiple particles in this telescope

	double num6Be{0.};

	// Coulomb correction constants (recommended by Bob)
	const double c1 = 0.;
	const double c2 = 1.5;
	
	// ROOT output
	TFile* ofile = new TFile("/data4/N9/mnt/analysis/e25001/rootout/C8_4pa_processed_run16-54_someneighbors_allCleanup_highEveto_10MeVfbdiff_Nmult.root", "RECREATE");
	ofile->cd();
	TH2I* p2_csicombos = new TH2I("p2_csicombos", "p2_csicombos", 7, 0, 7, 7, 0, 7);
	TDirectoryFile* dirInvMass = new TDirectoryFile("InvMass", "InvMass");
	TDirectory* dir8C = dirInvMass->mkdir("8C", "8C");
	dir8C->cd();
	TH1I* Be6_subevents = new TH1I("Be6_subevents", "Be6_subevents", 200, 0, 16);
	TH1I* Erel_8C_4pa = new TH1I("Erel_8C_4pa", "Erel_8C_4pa", 800, 0, 17);
	TH1I* O12_Erel_mixedEvents = new TH1I("O12_Erel_mixedEvents", "O12_Erel_mixedEvents", 200, 4, 15);
	TH1D* O12_Erel_mixedEventsCoulomb = new TH1D("O12_Erel_mixedEventsCoulomb", "O12_Erel_mixedEventsCoulomb", 200, 4, 15);
	TProfile* a8C_corrFunc = new TProfile("a8C_corrFunc", "1 + R(E)", 200, 0, 12);

	// Wood class for tree output
	correl.zeroMask();
	correl.proton.mask[0] = 1;
	correl.proton.mask[1] = 1;
	correl.proton.mask[2] = 1;
	correl.proton.mask[3] = 1;
	correl.alpha.mask[0]  = 1;
	wood C8_4pa(correl, "t_C8_4pa", dir8C, false);
	{
		TTree* tout = C8_4pa.getTree();
		tout->Branch("num6Be", &num6Be);
	}
	
	// Primary TTreeReader variables
	TTreeReader reader(tree);
	TTreeReaderValue<deque<wood::GobbiOut>> fragsRV(reader, "gobbiFrags");
	TTreeReaderArray<int> NfrontRV(reader, "Nfront");
	TTreeReaderArray<int> NbackRV(reader, "Nback");
	TTreeReaderArray<int> NcsiRV(reader, "Ncsi");
	TTreeReaderValue<double> Erel_8CRV(reader, "Erel");
	TTreeReaderValue<double> ExRV(reader, "Ex");
	TTreeReaderValue<double> VcmRV(reader, "Vcm");
	TTreeReaderValue<double> thetaCMRV(reader, "thetaCM");
	TTreeReaderValue<int> runnumRV(reader, "runnum");
	TTreeReaderValue<int> beamZRV(reader, "beamZ");
	deque<wood::GobbiOut> frags;
	double Erel_8C, Ex, Vcm, thetaCM;
	int runnum, beamZ;

	// Event mixing output variables
	double Erel_12O_bkgd;
	TTree* tmix = new TTree("tmix_O12", "tmix_O12");
	tmix->Branch("Erel_8C", &Erel_8C);
	tmix->Branch("Erel_12O_bkgd", &Erel_12O_bkgd);

	// Primary TTreeReader loop
	size_t localCounter{0};
	while (reader.Next()) {
		localCounter++;
		for (size_t i = 0; i < 4; i++) {
			multsP[i] = 0;
			multsA[i] = 0;
			pIDs[i].clear();
			aIDs[i].clear();
		}
		correl.reset();
		
		// Determine the proton and alpha multiplicities in each telescope
		frags = *fragsRV;
		if (frags.size() != 5)
			throw runtime_error("8C->4p+a event must have only 5 fragments!");
		for (size_t i = 0; i < frags.size(); i++) {
			wood::GobbiOut& frag = frags[i];
		
			// Particle types are ordered, so first four are protons and last is an alpha
			if (i < 4) {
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
			// 5th and last fragment should be alpha (heaviest),
			// and everything else should be protons
			sol->iZ = 1;
			sol->iA = 1;
			sol->mass = Mass_p;
			if (i == 4) {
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
		}

		/******** RE-PROCESSING ********/
		// With all the solutions filled and loaded into correl,
		// can now perform calculations

		// Retrieve inputs
		Erel_8C = *Erel_8CRV;
		Ex      = *ExRV;
		Vcm     = *VcmRV;
		thetaCM = *thetaCMRV;
		runnum  = *runnumRV;
		beamZ   = *beamZRV;

		// Loop through all combinations of 2p + a and perform 6Be reconstruction
		num6Be = 0.;
		for (size_t i = 0; i < 4; i++) {
			for (size_t j = i + 1; j < 4; j++) {
				correl.zeroMask();
				correl.alpha.mask[0]  = 1;
				correl.proton.mask[i] = 1;
				correl.proton.mask[j] = 1;
				correl.makeArray(1);
				float Erel_6Be = correl.findErel();
				Be6_subevents->Fill(Erel_6Be);
				num6Be += (double)((Erel_6Be > 0.) && (Erel_6Be < 1.8));
			}
		}
		if (num6Be > 0.) Erel_8C_4pa->Fill(Erel_8C);

		correl.zeroMask();
		correl.proton.mask[0] = 1;
		correl.proton.mask[1] = 1;
		correl.proton.mask[2] = 1;
		correl.proton.mask[3] = 1;
		correl.alpha.mask[0]  = 1;
		correl.makeOutput(1, C8_4pa, true);
		for (size_t i = 0; i < 4; i++) {
			C8_4pa.FillGobbiExtra(i, NfrontRV[i], NbackRV[i], NcsiRV[i]);
		}
		C8_4pa.Fill(Erel_8C, Ex, Vcm, thetaCM, runnum, beamZ);

		/******** SECONDARY TTreeReader LOOP FOR EVENT MIXING ********/

		// Only event mix for desired channel
		if (num6Be == 0.) continue;

		// Secondary TTreeReader variables
		TTreeReader reader2(tree);
		TTreeReaderValue<deque<wood::GobbiOut>> fragsRV2(reader2, "gobbiFrags");
		deque<wood::GobbiOut> frags2;

		// Secondary TTreeReader loop to make mixed events
		correl.alpha.mask[1] = 1;
		reader2.SetEntry(max(reader.GetCurrentEntry() - 400, 0LL));
		while (reader2.Next()) {

			// Skip if outside event mixing window
			if ((reader2.GetCurrentEntry() - reader.GetCurrentEntry()) > 400) break;
			else if ((reader2.GetCurrentEntry() - reader.GetCurrentEntry()) == 0) continue;

			frags2 = *fragsRV2;
			if (frags2.size() != 5)
				throw runtime_error("8C->4p+a event must have only 5 fragments!");

			// Only one alpha in each event, so no inner loop here
			// simply grab the last (4th) particle, which is the alpha
			size_t i = 4;
			wood::GobbiOut& frag = frags2[i];
			solution* sol        = &frag_sols[i];

			// Transfer input data back into solution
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
			sol->iZ        = 2;
			sol->iA        = 4;
			sol->mass      = Mass_alpha;

			// Now load extra alpha solution into correl
			correl.load(sol);
			correl.makeArray(1);

			// Calculate uncorrelated Erel
			Erel_12O_bkgd = correl.findErel();
			tmix->Fill();
			O12_Erel_mixedEvents->Fill(Erel_12O_bkgd);

			// Calculate example Coulomb corrected value using functional form of
			// correlation function from 10.1103/PhysRevC.108.044318, rearranged
			// slightly with some algebra
			double E_R = Erel_12O_bkgd - Erel_8C;
			if (E_R <= 0.0) continue;

			double num = 1.0 - exp(-E_R / c2);
			double exponent = (c1 - E_R) / c2;
			double weight = (exponent > 700.0) ? 0.0 : num / (1.0 + exp(exponent));
			O12_Erel_mixedEventsCoulomb->Fill(Erel_12O_bkgd, weight);
			a8C_corrFunc->Fill(E_R, weight);

			// At end of loop, remove extra alpha fragment in preparation for next loop
			correl.decrementParticle(2, 4); // Z, A
		}

		// Handle progress bar
		if (localCounter >= updateRate) {
			long double percentage = (long double)reader.GetCurrentEntry() / numentries * 100.0;
			cout << "\r[ " << setw(7) << fixed << setprecision(4) 
				   << percentage << "% ] Processing entries..." << setw(10) << " " << flush;

			localCounter = 0;
		}
	}
	
	cout << "=======================================================" << endl;
	for (size_t i = 0; i < 4; i++) {
		cout << "Telescope " << i << " statistics:" << endl;
		cout << "Single particle events: " << singleMults[i] << endl;
		cout << "Multi-particle events: " << multiMults[i] << endl;
		cout << "% Multi-particle events: " << (double)(multiMults[i]) / (double)(singleMults[i] + multiMults[i]) * 100. << endl;
	}
	cout << "=======================================================" << endl;
	
	ofile->Write();
	ofile->Close();
}
