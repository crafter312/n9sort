#include <deque>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

#include <TCutG.h>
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
 * like `LD_LIBRARY_PATH=".:$LD_LIBRARY_PATH" root -l -q "../macros/N11_3p2a_process.C+"`. This way, the various
 * library and ROOT dictionary files required for this to work are in the
 * current directory and can be loaded automatically.
 */

using namespace std;

void N11_3p2a_process() {

	// Read in file
	//TFile *file = TFile::Open("/data4/N9/mnt/analysis/e25001/rootout/sort_run16-54_noneighbors_hasCsITDCQDC_SiFBGates_CsIPSD_CsIrecal_-100tgatepsd.root");
	TFile *file = TFile::Open("/home/Li6Webb/Desktop/9N/n9sort/RootFiles/sort_run16-54_someneighbors_allCleanup_highEveto_10MeVfbdiff_Nmult.root");
	if (!file || file->IsZombie()) return;

	// Get TTree from file
	TTree *tree = (TTree*)file->Get("InvMass/11N/t_N11_3p2a");
	if (!tree) {
		file->Close();
		return;
	}
	const size_t numentries = tree->GetEntries();
	const size_t updateRate = 200;

	// Classes for re-processing input data
	solution frag_sols[5]; // 3 p 2 a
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
	double num8Be9BGated10C{0.};
	bool has8Be{false};

	// Coulomb correction constants (recommended by Bob)
	const double c1 = 0.;
	const double c2 = 1.5;
	
	//// ROOT output
	TFile* ofile = new TFile("/data4/N9/mnt/analysis/e25001/rootout/N11_3p2a_processed_run16-54_someneighbors_allCleanup_highEveto_10MeVfbdiff_Nmult.root", "RECREATE");
	ofile->cd();

	// Make outputs
	TH2I* p2_csicombos = new TH2I("p2_csicombos", "p2_csicombos", 7, 0, 7, 7, 0, 7);
	TH2I* a2_csicombos = new TH2I("a2_csicombos", "a2_csicombos", 7, 0, 7, 7, 0, 7);
	TDirectoryFile* dirInvMass = new TDirectoryFile("InvMass", "InvMass");
	TDirectory* dir11N = dirInvMass->mkdir("11N", "11N");
	dir11N->cd();
	TH1I* Be8_subevents = new TH1I("Be8_subevents", "Be8_subevents", 1000, 0, 10);
	TH1I* B9_subevents = new TH1I("B9_subevents_8Begate", "B9_subevents_8Begate", 200, 0, 12);
	TH1I* C10_subevents_8Be9Bgate = new TH1I("C10_subevents_8Be9Bgate", "C10_subevents_8Be9Bgate", 200, 0, 12);
	TH1I* C10_subevents_8Begate_9Bveto = new TH1I("C10_subevents_8Begate_9Bveto", "C10_subevents_8Begate_9Bveto", 200, 0, 12);
	TH1I* N11_Erel_8Begate = new TH1I("N11_Erel_8Begate", "N11_Erel_8Begate", 200, 0, 30);
	TH1I* N11_Erel_8Be9B10Cgates = new TH1I("N11_Erel_8Be9B10Cgates", "N11_Erel_8Be9B10Cgates", 200, 0, 30);
	TH1I* O12_Erel_mixedEvents = new TH1I("O12_Erel_mixedEvents", "O12_Erel_mixedEvents", 200, 4, 15);
	TH1D* O12_Erel_mixedEventsCoulomb = new TH1D("O12_Erel_mixedEventsCoulomb", "O12_Erel_mixedEventsCoulomb", 200, 4, 15);
	TProfile* p11N_corrFunc = new TProfile("p11N_corrFunc", "1 + R(E)", 200, 0, 12);

	// Wood class for tree output
	correl.zeroMask();
	correl.proton.mask[0] = 1;
	correl.proton.mask[1] = 1;
	correl.proton.mask[2] = 1;
	correl.alpha.mask[0]  = 1;
	correl.alpha.mask[1]  = 1;
	wood N11_3p2a(correl, "t_N11_3p2a", dir11N, false);
	{
		TTree* tout = N11_3p2a.getTree();
		tout->Branch("num8BeGated9B", &num8BeGated9B);
		tout->Branch("num8Be9BGated10C", &num8Be9BGated10C);
		tout->Branch("has8Be", &has8Be);
	}

	// Primary TTreeReader variables
	TTreeReader reader(tree);
	TTreeReaderValue<deque<wood::GobbiOut>> fragsRV(reader, "gobbiFrags");
	TTreeReaderArray<int> NfrontRV(reader, "Nfront");
	TTreeReaderArray<int> NbackRV(reader, "Nback");
	TTreeReaderArray<int> NcsiRV(reader, "Ncsi");
	TTreeReaderValue<double> Erel_11NRV(reader, "Erel");
	TTreeReaderValue<double> ExRV(reader, "Ex");
	TTreeReaderValue<double> VcmRV(reader, "Vcm");
	TTreeReaderValue<double> thetaCMRV(reader, "thetaCM");
	TTreeReaderValue<int> runnumRV(reader, "runnum");
	TTreeReaderValue<int> beamZRV(reader, "beamZ");
	deque<wood::GobbiOut> frags;
	double Erel_11N, Ex, Vcm, thetaCM;
	int runnum, beamZ;

	// Event mixing output variables
	double Erel_10C, Erel_12O_bkgd;
	TTree* tmix = new TTree("tmix_O12", "tmix_O12");
	tmix->Branch("Erel_10C", &Erel_10C);
	tmix->Branch("Erel_11N", &Erel_11N);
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
			throw runtime_error("11N->3p+2a event must have only 5 fragments!");
		for (size_t i = 0; i < frags.size(); i++) {
			wood::GobbiOut& frag = frags[i];
		
			// Particle types are ordered, so first three are protons and last two are alphas
			if (i < 3) {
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
			// 4th and 5th fragments (last two) should be alpha (heaviest),
			// and everything else should be protons
			sol->iZ = 1;
			sol->iA = 1;
			sol->mass = Mass_p;
			if ((i == 3) || (i == 4)) {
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
		num8Be9BGated10C         = 0.;
		has8Be                   = false;

		// Then, retrieve other inputs
		Erel_11N = *Erel_11NRV;
		Ex       = *ExRV;
		Vcm      = *VcmRV;
		thetaCM  = *thetaCMRV;
		runnum   = *runnumRV;
		beamZ    = *beamZRV;

		// Check for 8Be as marker of 10C decay pathway (there is only one, should be very clear with no background)
		correl.zeroMask();
		correl.alpha.mask[0] = 1;
		correl.alpha.mask[1] = 1;
		correl.makeArray(1);
		float Erel_8Be = correl.findErel();
		Be8_subevents->Fill(Erel_8Be);
		has8Be = (Erel_8Be > 0.f) && (Erel_8Be < .2f);

		// If contains 8Be subevent, reconstruct all 9B and 10C subevents.
		// Then fill dedicated histogram, and continue the event loop
		if (has8Be) {

			// First 9B subevents
			for (size_t i = 0; i < 3; i++) {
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

			// Then reconstruct 10C subevents
			correl.zeroMask();
			correl.alpha.mask[0] = 1;
			correl.alpha.mask[1] = 1;
			for (size_t i = 0; i < 3; i++) {
				for (size_t j = i + 1; j < 3; j++) {
					correl.proton.mask[i] = 1;
					correl.proton.mask[j] = 1;

					// Zero the remaining index
					correl.proton.mask[3 - i - j] = 0;

					correl.makeArray(1);
					Erel_10C = correl.findErel();
					if (num8BeGated9B > 0.) {
						num8Be9BGated10C += (double)((Erel_10C > 0.f) && (Erel_10C < 2.f));
						C10_subevents_8Be9Bgate->Fill(Erel_10C);
					}
					else if (num8BeGated9B == 0.)
						C10_subevents_8Begate_9Bveto->Fill(Erel_10C); 
				}
			}

			N11_Erel_8Begate->Fill(Erel_11N);
		}
		if (num8Be9BGated10C > 0.)
			N11_Erel_8Be9B10Cgates->Fill(Erel_11N);

		// Handle final output
		correl.zeroMask();
		correl.proton.mask[0] = 1;
		correl.proton.mask[1] = 1;
		correl.proton.mask[2] = 1;
		correl.alpha.mask[0]  = 1;
		correl.alpha.mask[1]  = 1;
		correl.makeOutput(1, N11_3p2a, true);
		for (size_t i = 0; i < 4; i++) {
			N11_3p2a.FillGobbiExtra(i, NfrontRV[i], NbackRV[i], NcsiRV[i]);
		}
		N11_3p2a.Fill(Erel_11N, Ex, Vcm, thetaCM, runnum, beamZ);

		/******** SECONDARY TTreeReader LOOP FOR EVENT MIXING ********/

		// Only event mix for desired channel
		if ((int)num8Be9BGated10C != 1) continue;

		// Secondary TTreeReader variables
		TTreeReader reader2(tree);
		TTreeReaderValue<deque<wood::GobbiOut>> fragsRV2(reader2, "gobbiFrags");
		deque<wood::GobbiOut> frags2;

		// Secondary TTreeReader loop to make mixed events
		correl.proton.mask[3] = 1;
		reader2.SetEntry(max(reader.GetCurrentEntry() - 200, 0LL));
		while (reader2.Next()) {

			// Skip if outside event mixing window
			if ((reader2.GetCurrentEntry() - reader.GetCurrentEntry()) > 200) break;
			else if ((reader2.GetCurrentEntry() - reader.GetCurrentEntry()) == 0) continue;

			frags2 = *fragsRV2;
			if (frags2.size() != 5)
				throw runtime_error("11N->3p+2a event must have only 5 fragments!");

			// Loop over only protons by skipping last two indices, since array is mass ordered (alphas last)
			for (size_t i = 0; i < frags2.size() - 2; i++) {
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

				// Only looping over protons
				sol->iZ   = 1;
				sol->iA   = 1;
				sol->mass = Mass_p;

				// Now load extra proton solution into correl
				correl.load(sol);
				correl.makeArray(1);

				// Calculate uncorrelated Erel
				Erel_12O_bkgd = correl.findErel();
				tmix->Fill();
				O12_Erel_mixedEvents->Fill(Erel_12O_bkgd);

				// Calculate example Coulomb corrected value using functional form of
				// correlation function from 10.1103/PhysRevC.108.044318, rearranged
				// slightly with some algebra
				double E_R = Erel_12O_bkgd - Erel_11N;
				if (E_R <= 0.0) continue;

				double num = 1.0 - exp(-E_R / c2);
				double exponent = (c1 - E_R) / c2;
				double weight = (exponent > 700.0) ? 0.0 : num / (1.0 + exp(exponent));
				O12_Erel_mixedEventsCoulomb->Fill(Erel_12O_bkgd, weight);
				p11N_corrFunc->Fill(E_R, weight);

				// At end of loop, remove extra proton fragment in preparation for next loop
				correl.decrementParticle(1, 1);
			}
		}

		// Handle progress bar
		if (localCounter >= updateRate) {
			long double percentage = (long double)reader.GetCurrentEntry() / numentries * 100.0;
			cout << "\r[ " << setw(7) << fixed << setprecision(4) 
				   << percentage << "% ] Processing entries..." << setw(10) << " " << flush;

			localCounter = 0;
		}
	}

	cout << endl;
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
