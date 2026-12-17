#include <deque>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

#include <TCutG.h>
#include <TFile.h>
#include <TF1.h>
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
 * like `LD_LIBRARY_PATH=".:$LD_LIBRARY_PATH" root -l -q "../macros/O13_3pd2a_process.C+"`. This way, the various
 * library and ROOT dictionary files required for this to work are in the
 * current directory and can be loaded automatically.
 */

using namespace std;

void O13_3pd2a_process() {

	// Read in file
	//TFile *file = TFile::Open("/data4/N9/mnt/analysis/e25001/rootout/sort_run16-54_noneighbors_hasCsITDCQDC_SiFBGates_CsIPSD_CsIrecal_-100tgatepsd.root");
	TFile *file = TFile::Open("/home/Li6Webb/Desktop/9N/n9sort/RootFiles/sort_all_someneighbors_allCleanup_highEveto_10MeVfbdiff_Nmult_half1.root");
	if (!file || file->IsZombie()) return;

	// Get TTree from file
	TTree *tree = (TTree*)file->Get("InvMass/13O/t_O13_3pd2a");
	if (!tree) {
		file->Close();
		return;
	}
	const size_t numentries = tree->GetEntries();
	const size_t updateRate = 200;

	// Classes for re-processing input data
	solution frag_sols[6]; // 3 p d 2 a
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
	
	//// ROOT output
	TFile* ofile = new TFile("/data4/N9/mnt/analysis/e25001/rootout/O13_3pd2a_processed_run16-54_someneighbors_allCleanup_highEveto_10MeVfbdiff_Nmult.root", "RECREATE");
	ofile->cd();

	// Make outputs
	TH2I* p2_csicombos = new TH2I("p2_csicombos", "p2_csicombos", 7, 0, 7, 7, 0, 7);
	TH2I* a2_csicombos = new TH2I("a2_csicombos", "a2_csicombos", 7, 0, 7, 7, 0, 7);
	TDirectoryFile* dirInvMass = new TDirectoryFile("InvMass", "InvMass");
	TDirectory* dir13O = dirInvMass->mkdir("13O", "13O");
	dir13O->cd();
	TH1I* Be8_subevents = new TH1I("Be8_subevents", "Be8_subevents", 1000, 0, 10);
	TH1I* B9_subevents = new TH1I("B9_subevents_8Begate", "B9_subevents_8Begate", 200, 0, 12);
	TH1I* C10_subevents_8Be9Bgate = new TH1I("C10_subevents_8Be9Bgate", "C10_subevents_8Be9Bgate", 200, 0, 12);
	TH1I* C10_subevents_8Begate_9Bveto = new TH1I("C10_subevents_8Begate_9Bveto", "C10_subevents_8Begate_9Bveto", 200, 0, 12);
	TH1I* O13_Erel_8Begate = new TH1I("O13_Erel_8Begate", "O13_Erel_8Begate", 200, 0, 30);
	TH1I* O13_Erel_8Be9B10Cgates = new TH1I("O13_Erel_8Be9B10Cgates", "O13_Erel_8Be9B10Cgates", 200, 0, 30);
	TH1D* Erel_d11N_correlated = new TH1D("Erel_d11N", "Erel_d11N", 50, 0, 20);
	TH1D* Erel_d11N_mixedEvents = new TH1D("Erel_d11N_mixedEvents", "Erel_d11N_mixedEvents", 50, 0, 20);
	TH1D* p11N_corrFunc = new TH1D("d11N_corrFunc", "1 + R(E)", 50, 0, 20);

	// Wood class for tree output
	correl.zeroMask();
	correl.proton.mask[0] = 1;
	correl.proton.mask[1] = 1;
	correl.proton.mask[2] = 1;
	correl.H2.mask[0]     = 1;
	correl.alpha.mask[0]  = 1;
	correl.alpha.mask[1]  = 1;
	wood O13_3pd2a(correl, "t_O13_3pd2a", dir13O, false);
	{
		TTree* tout = O13_3pd2a.getTree();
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
	TTreeReaderValue<double> Erel_13ORV(reader, "Erel");
	TTreeReaderValue<double> ExRV(reader, "Ex");
	TTreeReaderValue<double> VcmRV(reader, "Vcm");
	TTreeReaderValue<double> thetaCMRV(reader, "thetaCM");
	TTreeReaderValue<int> runnumRV(reader, "runnum");
	TTreeReaderValue<int> beamZRV(reader, "beamZ");
	deque<wood::GobbiOut> frags;
	double Erel_13O, Ex, Vcm, thetaCM;
	int runnum, beamZ;
	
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
		if (frags.size() != 6)
			throw runtime_error("13O->3p+d+2a event must have only 6 fragments!");
		for (size_t i = 0; i < frags.size(); i++) {
			wood::GobbiOut& frag = frags[i];
		
			// Particle types are ordered, so first three are protons and last two are alphas, with the deuteron in the fourth position (ignored)
			if (i < 3) {
				multsP[frag.itele]++;
				pIDs[frag.itele].push_back(frag.iCsI);
			}
			else if (i == 3) {
				// Not doing anything with the deuterons, just making sure they aren't added to the proton or alpha tracking variables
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
			// 4th fragment (middle) should be deuteron (heavier than proton, lighter than alpha)
			// 5th and 6th fragments (last two) should be alpha (heaviest),
			// and everything else should be protons
			sol->iZ = 1;
			sol->iA = 1;
			sol->mass = Mass_p;
			if (i == 4) {
				sol->iZ = 1;
				sol->iA = 2;
				sol->mass = Mass_d;
			}
			else if ((i == 4) || (i == 5)) {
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
		Erel_13O = *Erel_13ORV;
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
					double Erel_10C = correl.findErel();
					if (num8BeGated9B > 0.) {
						num8Be9BGated10C += (double)((Erel_10C > 0.f) && (Erel_10C < 2.f));
						C10_subevents_8Be9Bgate->Fill(Erel_10C);
					}
					else if (num8BeGated9B == 0.)
						C10_subevents_8Begate_9Bveto->Fill(Erel_10C); 
				}
			}
			
			O13_Erel_8Begate->Fill(Erel_13O);
		}

		// Handle final output
		correl.zeroMask();
		correl.proton.mask[0] = 1;
		correl.proton.mask[1] = 1;
		correl.proton.mask[2] = 1;
		correl.H2.mask[0]     = 1;
		correl.alpha.mask[0]  = 1;
		correl.alpha.mask[1]  = 1;
		correl.makeOutput(1, O13_3pd2a, true);
		for (size_t i = 0; i < 4; i++) {
			O13_3pd2a.FillGobbiExtra(i, NfrontRV[i], NbackRV[i], NcsiRV[i]);
		}
		O13_3pd2a.Fill(Erel_13O, Ex, Vcm, thetaCM, runnum, beamZ);

		// Only event mix and calculate other things for desired channel
		if ((int)num8Be9BGated10C <= 0) continue;

		O13_Erel_8Be9B10Cgates->Fill(Erel_13O);

		// Reconstruct the one possible 11N subevent, fill d11N relative
		// energy to histogram for use in correlation function calculation
		correl.zeroMask();
		correl.proton.mask[0] = 1;
		correl.proton.mask[1] = 1;
		correl.proton.mask[2] = 1;
		correl.alpha.mask[0]  = 1;
		correl.alpha.mask[1]  = 1;
		correl.makeArray(1);
		double Erel_11N = correl.findErel();
		double Erel_d11N = Erel_13O - Erel_11N;
		Erel_d11N_correlated->Fill(Erel_d11N);

		/******** SECONDARY TTreeReader LOOP FOR EVENT MIXING ********/

		// Secondary TTreeReader variables
		TTreeReader reader2(tree);
		TTreeReaderValue<deque<wood::GobbiOut>> fragsRV2(reader2, "gobbiFrags");
		deque<wood::GobbiOut> frags2;

		// Secondary TTreeReader loop to make mixed events
		correl.decrementParticle(1, 2); // important to decrement here since the original event already had a deuteron and we are just replacing it
		correl.H2.mask[0] = 1;
		reader2.SetEntry(max(reader.GetCurrentEntry() - 200, 0LL));
		while (reader2.Next()) {

			// Skip if outside event mixing window
			if ((reader2.GetCurrentEntry() - reader.GetCurrentEntry()) > 200) break;
			else if ((reader2.GetCurrentEntry() - reader.GetCurrentEntry()) == 0) continue;

			frags2 = *fragsRV2;
			if (frags2.size() != 6)
				throw runtime_error("13O->3p+d+2a event must have only 6 fragments!");

			// No inner loop because there is only one deuteron in each event
			size_t i = 3;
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
			sol->iZ        = 1;
			sol->iA        = 2;
			sol->mass      = Mass_d;

			// Now load extra deuteron solution into correl
			correl.load(sol);
			correl.makeArray(1);

			// Calculate uncorrelated Erel
			double Erel_13O_bkgd = correl.findErel();
			double Erel_d11N_bkgd = Erel_13O_bkgd - Erel_11N;
			Erel_d11N_mixedEvents->Fill(Erel_d11N_bkgd);

			// At end of loop, remove extra deuteron fragment in preparation for next loop
			correl.decrementParticle(1, 2);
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

	// Divide d11N histograms to get correlation function
	Erel_d11N_correlated->Sumw2();
	Erel_d11N_mixedEvents->Sumw2();
	p11N_corrFunc->Sumw2();
	p11N_corrFunc->Divide(Erel_d11N_correlated, Erel_d11N_mixedEvents);

	// Scale histogram so that it goes asymptotically to 1
	double xmax_asymptote = 15.;
	TF1* line = new TF1("line", "pol0", 12., xmax_asymptote);
	p11N_corrFunc->Fit(line, "RN");
	double y_fit = line->GetParameter(0);
	if (y_fit == 0.) {
		cerr << "Fitted value is 0; cannot compute scale factor." << endl;
		ofile->Write();
		ofile->Close();
		return;
	}
	double scale_factor = 1.0 / y_fit;
	p11N_corrFunc->Scale(scale_factor);

	// Draw horizontal line at y = 1
	double xmin = p11N_corrFunc->GetXaxis()->GetXmin();
	double xmax = p11N_corrFunc->GetXaxis()->GetXmax();
	TF1* unity = new TF1("unity", "pol1", xmin, xmax);
	unity->FixParameter(0, 1);
	unity->FixParameter(1, 0);
	unity->SetLineStyle(9);
	unity->SetLineColor(kRed);
	p11N_corrFunc->GetListOfFunctions()->Add(unity);

	// Fit correlation function to histogram
	const char* corrFormula = "(1.0 - exp(-x / [1])) / (1.0 + exp(([0] - x) / [1]))";

	TF1* f_corr = new TF1("f_corr", corrFormula, xmin, xmax_asymptote);
	f_corr->SetParNames("c1", "c2");
	f_corr->SetParameters(0.0, 1.5);
	f_corr->SetParLimits(1, 1e-3, 50.0); // keep c2 positive

	// Use "+" so fitting does not clear other functions already on p11N_corrFunc
	p11N_corrFunc->Fit(f_corr, "R+");

	// Remove the fit-range function so it isn't left clipped to xmax_asymptote
	if (auto* oldFunc = p11N_corrFunc->GetFunction("f_corr")) {
		  p11N_corrFunc->GetListOfFunctions()->Remove(oldFunc);
	}

	// Create a full-range TF1 using the formula string and copy fitted parameters
	TF1* f_corr_full = new TF1("f_corr_full", corrFormula, xmin, xmax);
	f_corr_full->SetParNames("c1", "c2");
	f_corr_full->SetParameters(f_corr->GetParameters());
	f_corr_full->SetNpx(500); // smoother curve across the full x range

	p11N_corrFunc->GetListOfFunctions()->Add(f_corr_full);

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
