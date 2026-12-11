#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include <Fit/Fitter.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TH1.h>
#include <TList.h>
#include <TMath.h>
#include <TPad.h>
#include <TStyle.h>
#include <TTree.h>
#include <TTreeReader.h>

using namespace std;

// Custom fit struct to use with ROOT::Fit::Fitter
// This way, the background histogram can be filled
// once at the beginning of each iteration and then
// simply sampled for every point in that iteration.
struct MassFitFCN {
	const TH1* hData;       // histogram to be fit
	TTree* tmix;            // tree holding mixed events for background
	TH1D* hBkg;             // histogram to hold event mixing background
	vector<double> lastPar; // vector of last iteration's parameters
	double avgmin, avgmax;  // min and max of window to be used to calculate average amplitude of background

	const int npar = 6;     // adjust to match total expected parameter count

	MassFitFCN(TH1* data, TTree* tree, double min, double max)
		: hData(data), tmix(tree), avgmin(min), avgmax(max) {
		hBkg = new TH1D(
	  	"hBkg_iter", "Mixed + Coulomb Bkg",
	  	data->GetNbinsX(),
	  	data->GetXaxis()->GetXmin(),
	  	data->GetXaxis()->GetXmax()
	  );
		hBkg->SetDirectory(nullptr);
		hBkg->Sumw2(); // So that errors are correctly manipulated when operating on the histogram
	}

	/**
	 * Fill background histogram from input tree of mixed events, and also scale the background
	 * @param par Array of fit parameters (see `MassFitFCN::operator()` for explanation of array contents)
	 */
	void BuildMixedBackground(const double* par) {
		hBkg->Reset();
		TTreeReader reader(tmix);
		TTreeReaderValue<double> Erel_12O_bkgdRV(reader, "Erel_12O_bkgd");
		TTreeReaderValue<double> Erel_11NRV(reader, "Erel_11N");
		while (reader.Next()) {
			double Erel_12O = *Erel_12O_bkgdRV;
			double E_R = Erel_12O - *Erel_11NRV;
			if (E_R <= 0.0) continue;

			double num = 1.0 - std::exp(-E_R / par[2]);
			double exponent = (par[1] - E_R) / par[2];
			double weight = (exponent > 700.0) ? 0.0 : num / (1.0 + std::exp(exponent));
			hBkg->Fill(Erel_12O, weight);
		}

		NormalizeBackground(par);
	}

	/**
	 * Normalize the event mixing background by scaling it's maximum to ~1, done by integrating the
	 * background over some window and then dividing by the window width to avoid numerical
	 * instabilities from directly averaging to the maximum bin (since that bin can change discretely)
	 */
	void NormalizeBackground(const double* par) {
		int b1 = hBkg->FindBin(avgmin);
		int b2 = hBkg->FindBin(avgmax);
		double refHeight = hBkg->Integral(b1, b2) / (b2 - b1 + 1);
		if (refHeight > 0. && isfinite(refHeight)) {
			hBkg->Scale(1. / refHeight);
		}
		else {
			cout << "WARNING: invalid background amplitude " << refHeight << " inside region [" << b1 << ", " << b2 << "] for params" << endl;
			cout << "par[0]: " << par[0] << ", par[1]: " << par[1] << ", par[2]: " << par[2] << ", par[3]: " << par[3] << ", par[4]: " << par[4] << ", par[5]: " << par[5] << endl;
		}
	}

	double EvalPeaks(double x, const double* par) const {
		return par[3] * TMath::Gaus(x, par[4], par[5]);
	}

	/**
	 * Called by ROOT::Fit::Fitter to retrieve chi squared as a function of fit parameters
	 * @param par[0] Background amplitude
	 * @param par[1] Background c1 parameter (see doi 10.1103/PhysRevC.108.044318)
	 * @param par[2] Background c2 parameter (see doi 10.1103/PhysRevC.108.044318)
	 * @param par[3] Gaussian amplitude
	 * @param par[4] Gaussian mean
	 * @param par[5] Gaussian sigma
	 */
	double operator()(const double* par) {

		// Rebuild histogram once for this parameter vector
		if (vector<double>(par, par + npar) != lastPar) {
			if ((lastPar.size() != npar) || (lastPar[1] != par[1]) || (lastPar[2] != par[2]))
				BuildMixedBackground(par);    // fill and scale the background histogram
			lastPar.assign(par, par + npar);
		}

		// Loop through X bins and calculate chi squared
		double chi2 = 0.0;
		for (size_t i = 1; i <= hData->GetNbinsX(); i++) {
			double x   = hData->GetBinCenter(i);
			double obs = hData->GetBinContent(i);
			double err = hData->GetBinError(i);
			if (err <= 0.0) continue;

			double bkg    = par[0] * hBkg->GetBinContent(i); // data and background histograms are binned the same (see constructor)
			double bkgerr = abs(par[0]) * hBkg->GetBinError(i);
			double fit    = bkg + EvalPeaks(x, par);
			double diff   = obs - fit;
			chi2 += (diff * diff) / ((err* err) + (bkgerr*bkgerr));
		}
		return chi2;
	}
};

void Plot10CSimple() {
	string ifdir  = "/data4/N9/mnt/analysis/e25001/rootout/";
	//string ifname = "O12_4p2a_processed_all_noneighbors_hasCsITDCQDC_SiFBGates_CsIPSD_CsIrecal_p+3MeV.root";
	string ifname = "O12_4p2a_processed_all_someneighbors_allCleanup_highEveto_1MeVfbdiff_SidTthresh_2mult.root";

	double xtitleoff = 1.;
	double ytitleoff = .9;

	// Set default style attributes
	TStyle* Sty = new TStyle("MyStyle", "MyStyle");
	Sty->SetOptTitle(0);
	Sty->SetOptStat(0);
	Sty->SetLineWidth(3);
	Sty->SetPalette(kBird);
	Sty->SetCanvasColor(10);
	Sty->SetCanvasBorderMode(0);
	Sty->SetFrameLineWidth(0);
	Sty->SetFrameFillColor(10);
	Sty->SetPadColor(10);
	Sty->SetPadTickX(1);
	Sty->SetPadTickY(1);
	Sty->SetPadBottomMargin(0.15);
	Sty->SetPadTopMargin(0.06);
	Sty->SetPadLeftMargin(0.12);
	Sty->SetPadRightMargin(0.14);
	Sty->SetHistLineWidth(3);
	Sty->SetFuncWidth(3);
	Sty->SetFuncColor(kGreen);
	Sty->SetLineWidth(3);
	Sty->SetLabelSize(0.05, "xyz");
	Sty->SetLabelOffset(0.01, "y");
	Sty->SetLabelOffset(0.01, "x");
	Sty->SetLabelColor(kBlack, "xyz");
	Sty->SetTitleSize(0.06, "y");
	Sty->SetTitleSize(0.06, "x");
	Sty->SetTitleOffset(ytitleoff, "y");
	Sty->SetTitleOffset(xtitleoff, "x");
	Sty->SetTitleFillColor(10);
	Sty->SetTitleTextColor(kBlack);
	Sty->SetTickLength(.05, "xz");
	Sty->SetTickLength(.025, "y");
	Sty->SetNdivisions(10, "y");
	Sty->SetNdivisions(10, "x");
	Sty->SetEndErrorSize(0);
	Sty->SetTextFont(42);
	gROOT->Reset();
	gROOT->SetStyle("MyStyle");
	gROOT->ForceStyle();

	// Open TTree for desired invariant mass channel
	TFile* ifile = TFile::Open((ifdir + ifname).c_str());
	if (!ifile || ifile->IsZombie()) {
		cerr << "Input file " << ifdir + ifname << " does not exist or cannot be opened" << endl;
		return;
	}
	string hname = "12O/C10_subevents_8Be9Bgate";
	TH1* hist = (TH1*)ifile->Get((string("InvMass/") + hname).c_str());
	if (!hist) {
		cerr << "Histogram " << hname << " not found in file or could not be opened" << endl;
		ifile->Close();
		return;
	}
	TH1* histCopy = (TH1*)hist->Clone();

	// Find or make canvas
	const size_t canw = 1000;
	const size_t canh = 610;
	TCanvas* mycan = (TCanvas*)gROOT->FindObjectAny("mycan");
	if (!mycan) mycan = new TCanvas("mycan", "", canw, canh);

	string xtitle = "E_{rel} 2p+2#alpha (MeV, ^{8}Be && ^{9}B g.s. gates)";
	string ytitle = "Counts per bin";

	hist->SetLineColor(kBlack); // `kBlue+2` is the default blue shade used when plotting histograms via `TTree::Draw`
	hist->SetMarkerStyle(20);
	hist->GetXaxis()->SetTitle(xtitle.c_str());
	hist->GetXaxis()->CenterTitle();
	hist->GetYaxis()->SetTitle(ytitle.c_str());
	hist->GetYaxis()->CenterTitle();
	hist->Draw("EX0P");

	// Fit Parameters:
	// par[0]: Background Amplitude
	// par[1]: Background X Position
	// par[2]: Background Tail (exponential) Parameter
	// par[3]: Background Asymmetry (gaussian sigma)
	// par[4]: Peak 1 Amplitude
	// par[5]: Peak 1 Mean
	// par[6]: Peak 1 Sigma
	// par[7]: Peak 2 Amplitude
	// par[8]: Peak 2 Mean
	// par[9]: Peak 2 Sigma

	TF1* fit = new TF1("10C_tot","((0.5*[0]/[2])*TMath::Exp((([1]-x)/[2])+(0.5*[3]*[3]/([2]*[2])))*(1-TMath::Erf((1/sqrt(2))*((([1]-x)/[3])+([3]/[2])))))+gaus(4)+gaus(7)");

	// The initial parameters for the background I got from putting the background function
	// into Desmos and playing around with it until I got a good shape, scaled down slightly
	// in amplitude because I'm now fitting a slightly different histogram
	fit->SetParameter(0, 742);
	fit->SetParameter(1, 2.8);
	fit->SetParLimits(1, 0, 10);
	fit->SetParameter(2, 2.7);
	fit->SetParameter(3, 0.967);

	// First peak
	fit->SetParameter(4, 160);       // initial visually estimated value
	fit->SetParLimits(4, 80, 200);
	fit->FixParameter(5, 1.4509120); // calculated from 5.18 MeV 10C state minus the Q value for 2p+2a (see 10.1103/PhysRevC.75.051304)
	fit->SetParameter(6, 0.676);     // also from playing around in Desmos
	fit->SetParLimits(6, 0.1, 1.5);

	// Second peak (rough estimates)
	fit->SetParameter(7, 60);
	fit->SetParLimits(7, 10, 100);
	fit->FixParameter(8, 5.960912); // calculated from 9.69 MeV 10C state minus the Q value for 2p+2a (see 10.1103/PhysRevC.84.014320)
	fit->SetParameter(9, 0.8);
	fit->SetParLimits(9, 0.2, 2);

	fit->SetLineColor(kRed);
	hist->Fit(fit);

	double xMin = hist->GetXaxis()->GetBinLowEdge(hist->GetXaxis()->GetFirst());
	double xMax = hist->GetXaxis()->GetBinUpEdge(hist->GetXaxis()->GetLast());

	TF1* background = new TF1("10C_background","(0.5*[0]/[2])*TMath::Exp((([1]-x)/[2])+(0.5*[3]*[3]/([2]*[2])))*(1-TMath::Erf((1/sqrt(2))*((([1]-x)/[3])+([3]/[2]))))", xMin, xMax);
	background->SetParameter(0, fit->GetParameter(0));
	background->SetParameter(1, fit->GetParameter(1));
	background->SetParameter(2, fit->GetParameter(2));
	background->SetParameter(3, fit->GetParameter(3));
	background->SetLineColor(kBlue+2);
	background->SetLineStyle(9);
	background->Draw("same");

	TF1* peak1 = new TF1("10C_peak1","gaus(0)", xMin, xMax);
	peak1->SetParameter(0, fit->GetParameter(4));
	peak1->SetParameter(1, fit->GetParameter(5));
	peak1->SetParameter(2, fit->GetParameter(6));
	peak1->SetLineColor(kGreen);
	peak1->SetLineStyle(9);
	peak1->Draw("same");

	TF1* peak2 = new TF1("10C_peak2","gaus(0)", xMin, xMax);
	peak2->SetParameter(0, fit->GetParameter(7));
	peak2->SetParameter(1, fit->GetParameter(8));
	peak2->SetParameter(2, fit->GetParameter(9));
	peak2->SetLineColor(kGreen);
	peak2->SetLineStyle(9);
	peak2->Draw("same");

	

	TLegend* legend = new TLegend(0.54, 0.76, 0.86, 0.94);
	legend->AddEntry(hist, "Data", "ep");
	legend->AddEntry(fit, "Total fit", "l");
	legend->AddEntry(peak1, "^{10}C E*=5.18 MeV", "l");
	legend->AddEntry(peak2, "^{10}C E*=9.69 MeV", "l");
	legend->AddEntry(background, "Background", "l");
	legend->Draw();

	double peakMin = 0.;
	double peakMax = 2.;
	double Ipeak = peak1->Integral(peakMin, peakMax);
	double Iback = background->Integral(peakMin, peakMax);
	const double IbackSAVE = Iback;
	double Itot  = Ipeak + Iback;
	cout << "% signal     = " << Ipeak / Itot * 100. << "%" << endl;
	cout << "% background = " << Iback / Itot * 100. << "%" << endl;

	mycan->Print("Canvas_1.eps", "eps");

	//// Fit with Fermi background instead

	// Find or make canvas
	TCanvas* mycan2 = (TCanvas*)gROOT->FindObjectAny("mycan2");
	if (!mycan2) mycan2 = new TCanvas("mycan2", "", canw, canh);

	histCopy->SetLineColor(kBlack); // `kBlue+2` is the default blue shade used when plotting histograms via `TTree::Draw`
	histCopy->SetMarkerStyle(20);
	histCopy->GetXaxis()->SetTitle(xtitle.c_str());
	histCopy->GetXaxis()->CenterTitle();
	histCopy->GetYaxis()->SetTitle(ytitle.c_str());
	histCopy->GetYaxis()->CenterTitle();
	histCopy->Draw("EX0P");

	// Fit Parameters:
	// par[0]: Background Amplitude
	// par[1]: Background X Position
	// par[2]: Background Exponential Parameter
	// par[4]: Peak Amplitude
	// par[5]: Peak Mean
	// par[6]: Peak Sigma

	TF1* fit2 = new TF1("10C_tot2","([0]/(TMath::Exp([2]*([1]-x))+1.))+gaus(3)", 0, 4.5);
	fit2->SetRange(0, 4.5);

	// Background
	fit2->SetParameter(0, 140);       // visually estimated
	fit2->SetParLimits(0, 100, 180);
	fit2->SetParameter(1, 2.1);       // visually estimated
	fit2->SetParLimits(1, 1, 3);
	fit2->SetParameter(2, 0.1);       // idk what this one looks like, just picked a value and crossed my fingers

	// First peak
	fit2->SetParameter(3, 160);       // initial visually estimated value
	fit2->SetParLimits(3, 80, 200);
	fit2->FixParameter(4, 1.4509120); // calculated from 5.18 MeV 10C state minus the Q value for 2p+2a (see 10.1103/PhysRevC.75.051304)
	fit2->SetParameter(5, 0.676);     // also from playing around in Desmos
	fit2->SetParLimits(5, 0.1, 1.5);

	fit2->SetLineColor(kRed);
	histCopy->Fit(fit2, "R");

	xMin = histCopy->GetXaxis()->GetBinLowEdge(histCopy->GetXaxis()->GetFirst());

	TF1* background2 = new TF1("10C_background2","[0]/(TMath::Exp([2]*([1]-x))+1.)", xMin, 4.5);
	background2->SetParameter(0, fit2->GetParameter(0));
	background2->SetParameter(1, fit2->GetParameter(1));
	background2->SetParameter(2, fit2->GetParameter(2));
	background2->SetLineColor(kBlue+2);
	background2->SetLineStyle(9);
	background2->Draw("same");

	TF1* peak = new TF1("10C_peak","gaus(0)", xMin, 4.5);
	peak->SetParameter(0, fit2->GetParameter(3));
	peak->SetParameter(1, fit2->GetParameter(4));
	peak->SetParameter(2, fit2->GetParameter(5));
	peak->SetLineColor(kGreen);
	peak->SetLineStyle(9);
	peak->Draw("same");

	TLegend* legend2 = new TLegend(0.54, 0.76, 0.86, 0.94);
	legend2->AddEntry(histCopy, "Data", "ep");
	legend2->AddEntry(fit2, "Total fit", "l");
	legend2->AddEntry(peak, "^{10}C E*=5.18 MeV", "l");
	legend2->AddEntry(background2, "Background", "l");
	legend2->Draw();

	Ipeak = peak->Integral(peakMin, peakMax);
	Iback = background2->Integral(peakMin, peakMax);
	Itot  = Ipeak + Iback;
	cout << "% signal     = " << Ipeak / Itot * 100. << "%" << endl;
	cout << "% background = " << Iback / Itot * 100. << "%" << endl;

	mycan2->Print("Canvas_2.eps", "eps");




	//// Now fit 2p channel (8Be gate + 9B veto)

	hname = "12O/C10_subevents_8Begate_9Bveto";
	TH1* hist3 = (TH1*)ifile->Get((string("InvMass/") + hname).c_str());
	if (!hist3) {
		cerr << "Histogram " << hname << " not found in file or could not be opened" << endl;
		ifile->Close();
		return;
	}

	// Find or make canvas
	TCanvas* mycan3 = (TCanvas*)gROOT->FindObjectAny("mycan3");
	if (!mycan3) mycan3 = new TCanvas("mycan3", "", canw, canh);

	xtitle = "E_{rel} 2p+2#alpha (MeV, ^{8}Be && !^{9}B g.s. gates)";

	hist3->SetLineColor(kBlack); // `kBlue+2` is the default blue shade used when plotting histograms via `TTree::Draw`
	hist3->SetMarkerStyle(20);
	hist3->GetXaxis()->SetTitle(xtitle.c_str());
	hist3->GetXaxis()->CenterTitle();
	hist3->GetYaxis()->SetTitle(ytitle.c_str());
	hist3->GetYaxis()->CenterTitle();
	hist3->Draw("EX0P");

	// Fit Parameters:
	// par[0]: Background Amplitude
	// par[1]: Background X Position
	// par[2]: Background Tail (exponential) Parameter
	// par[3]: Background Asymmetry (gaussian sigma)
	// par[4]: Peak Amplitude
	// par[5]: Peak Mean
	// par[6]: Peak Sigma

	TF1* fit3 = new TF1("10C_tot3","((0.5*[0]/[2])*TMath::Exp((([1]-x)/[2])+(0.5*[3]*[3]/([2]*[2])))*(1-TMath::Erf((1/sqrt(2))*((([1]-x)/[3])+([3]/[2])))))+gaus(4)");
	fit3->SetParameter(0, 350);
	fit3->SetParameter(1, 2.8);
	fit3->SetParLimits(1, 0, 10);
	fit3->SetParameter(2, 2.7);
	fit3->SetParameter(3, 0.967);
	fit3->SetParameter(4, 20);        // initial visually estimated value
	fit3->SetParLimits(4, 5, 30);
	fit3->FixParameter(5, 1.5709120); // calculated from 5.30 MeV 10C state minus the Q value for 2p+2a (see 10.1103/PhysRevC.75.051304)
	fit3->SetParameter(6, 0.676);     // also from playing around in Desmos
	fit3->SetParLimits(6, 0.1, 1.5);
	fit3->SetLineColor(kRed);
	hist3->Fit(fit3);

	xMin = hist3->GetXaxis()->GetBinLowEdge(hist3->GetXaxis()->GetFirst());
	xMax = hist3->GetXaxis()->GetBinUpEdge(hist3->GetXaxis()->GetLast());

	TF1* background3 = new TF1("10C_background3","(0.5*[0]/[2])*TMath::Exp((([1]-x)/[2])+(0.5*[3]*[3]/([2]*[2])))*(1-TMath::Erf((1/sqrt(2))*((([1]-x)/[3])+([3]/[2]))))", xMin, xMax);
	background3->SetParameter(0, fit3->GetParameter(0));
	background3->SetParameter(1, fit3->GetParameter(1));
	background3->SetParameter(2, fit3->GetParameter(2));
	background3->SetParameter(3, fit3->GetParameter(3));
	background3->SetLineColor(kBlue+2);
	background3->SetLineStyle(9);
	background3->Draw("same");

	TF1* peak3 = new TF1("10C_peak3","gaus(0)", xMin, xMax);
	peak3->SetParameter(0, fit3->GetParameter(4));
	peak3->SetParameter(1, fit3->GetParameter(5));
	peak3->SetParameter(2, fit3->GetParameter(6));
	peak3->SetLineColor(kGreen);
	peak3->SetLineStyle(9);
	peak3->Draw("same");

	TLegend* legend3 = new TLegend(0.54, 0.76, 0.86, 0.94);
	legend3->AddEntry(hist3, "Data", "ep");
	legend3->AddEntry(fit3, "Total fit", "l");
	legend3->AddEntry(peak3, "^{10}C E*=5.30 MeV", "l");
	legend3->AddEntry(background3, "Background", "l");
	legend3->Draw();

	Ipeak = peak3->Integral(peakMin, peakMax);
	Iback = background3->Integral(peakMin, peakMax);
	Itot  = Ipeak + Iback;
	cout << "% signal     = " << Ipeak / Itot * 100. << "%" << endl;
	cout << "% background = " << Iback / Itot * 100. << "%" << endl;

	mycan3->Print("Canvas_3.eps", "eps");

	/******** 12O BACKGROUND ********/
	// Next, what I can do is create a sideband gate in the 10C spectrum
	// to see what the corresponding 12O background looks like. Basically,
	// I make a 12O spectrum for the sideband gate. I then scale this
	// sideband spectrum by the ratio between the background integral in
	// the signal region and the background integral in the sideband
	// region. This gives me a background for the 12O spectrum.

	// Get 10C gated histogram
	hname = "12O/O12_Erel_8Be9B10Cgates";
	TH1* hist4a = (TH1*)ifile->Get((string("InvMass/") + hname).c_str());
	if (!hist4a) {
		cerr << "Histogram " << hname << " not found in file or could not be opened" << endl;
		ifile->Close();
		return;
	}

	// Get sideband gated histogram
	hname = "12O/O12_Erel_8Be9Bgated10Csideband";
	TH1F* hist4b = (TH1F*)ifile->Get((string("InvMass/") + hname).c_str());
	if (!hist4b) {
		cerr << "Histogram " << hname << " not found in file or could not be opened" << endl;
		ifile->Close();
		return;
	}

	// Find or make fourth canvas
	TCanvas* mycan4 = (TCanvas*)gROOT->FindObjectAny("mycan4");
	if (!mycan4) mycan4 = new TCanvas("mycan4", "", canw, canh);

	// Plot data
	xtitle = "E_{rel} 4p+2#alpha (MeV, ^{8}Be and ^{9}B gates)";
	hist4a->Rebin(4);
	hist4a->SetLineColor(kBlack);
	hist4a->SetMarkerStyle(20);
	hist4a->GetXaxis()->SetRangeUser(4, 15);
	hist4a->GetXaxis()->SetTitle(xtitle.c_str());
	hist4a->GetXaxis()->CenterTitle();
	hist4a->GetYaxis()->SetTitle(ytitle.c_str());
	hist4a->GetYaxis()->CenterTitle();
	hist4a->Draw("EX0P");

	// Plot scaled sideband background
	double Isideband = background->Integral(2, 3);
	hist4b->Rebin(4);
	hist4b->Scale(IbackSAVE / Isideband);
	hist4b->SetLineColor(kBlue+2); // `kBlue+2` is the default blue shade used when plotting histograms via `TTree::Draw`
	hist4b->SetLineStyle(9);
	hist4b->Draw("HIST SAME");

	// Draw legend
	TLegend* legend4 = new TLegend(0.5, 0.76, 0.86, 0.94);
	legend4->AddEntry(hist4a, "Data, ^{10}C E*=5.18 MeV gate", "ep");
	legend4->AddEntry(hist4b, "Sideband bkgd. (scaled)", "l");
	legend4->Draw();

	mycan4->Print("Canvas_4.eps", "eps");

	// Find or make fifth canvas
	TCanvas* mycan5 = (TCanvas*)gROOT->FindObjectAny("mycan5");
	if (!mycan5) mycan5 = new TCanvas("mycan5", "", canw, canh);

	xtitle = "E_{rel} 4p+2#alpha (MeV, ^{10}C E*=5.18 MeV, bkgd. sub.)";
	hist4b->Sumw2(); // Make sure errors are carried through correctly upon operation
	hist4a->Sumw2(); // Make sure errors are carried through correctly upon operation
	hist4a->Add(hist4b, -1);
	hist4a->GetXaxis()->SetTitle(xtitle.c_str());
	hist4a->GetYaxis()->SetTitle("");
	hist4a->Draw("EX0P");

	mycan5->Print("Canvas_5.eps", "eps");

	/******** FIT WITH EVENT MIXING BACKGROUND ********/

	// Get TTree containing mixed events
	string ifname2 = "N11_3p2a_processed_run16-54_someneighbors_allCleanup_highEveto_10MeVfbdiff_Nmult.root";
	TFile* ifile2 = TFile::Open((ifdir + ifname2).c_str());
	if (!ifile2 || ifile2->IsZombie()) {
		cerr << "Input file " << ifdir + ifname2 << " does not exist or cannot be opened" << endl;
		return;
	}
	string tname = "11N/tmix_O12";
	TTree* tmix = (TTree*)ifile2->Get((string("InvMass/") + tname).c_str());
	if (!tmix) {
		cerr << "Tree " << tname << " not found in file or could not be opened" << endl;
		ifile2->Close();
		return;
	}

	MassFitFCN* fitfcn = new MassFitFCN(hist4a, tmix, 10., 14.);
	ROOT::Fit::Fitter fitter;

	// Initial parameters (from visual inspection/estimation)
	double initParams[6] = { 20., 0., 1.5, 43., 7.6, 1. }; // length must match fitfcn->npar
	fitter.Config().SetParamsSettings(fitfcn->npar, initParams);
	fitter.Config().ParSettings(0).SetLimits(1., 100.);
	//fitter.Config().ParSettings(1).Fix();
	fitter.Config().ParSettings(1).SetLimits(0., 3.);
	fitter.Config().ParSettings(2).SetLimits(0.0000001, 10.);
	fitter.Config().ParSettings(3).SetLimits(20., 80.);
	fitter.Config().ParSettings(4).SetLimits(7., 8.4);
	fitter.Config().ParSettings(5).SetLimits(0.05, 2.);
	fitter.Config().MinimizerOptions().SetMinimizerType("Minuit2");
	fitter.Config().MinimizerOptions().SetMinimizerAlgorithm("Migrad");
	fitter.Config().MinimizerOptions().SetPrintLevel(2);

	fitter.SetFCN(fitfcn->npar, *fitfcn, nullptr, hist4a->GetNbinsX(), 1); // 1 is least square fit
	fitter.FitFCN();
	fitter.Result().Print(cout);

	// Draw results and save histogram
	const double* pf = fitter.Result().GetParams();
	if (!pf) {
		cerr << "Error: fitter returned null parameter pointer." << endl;
		return;
	}
	if (!fitfcn->hBkg) {
		cerr << "Error: fitfcn->hBkg is null." << endl;
		return;
	}
	if (!mycan5) {
		cerr << "Error: mycan5 is null." << endl;
		return;
	}
	fitfcn->BuildMixedBackground(pf);
	fitfcn->hBkg->Scale(pf[0]);
	fitfcn->lastPar.assign(pf, pf + fitfcn->npar);

	double xmin = hist4a->GetXaxis()->GetXmin();
	double xmax = hist4a->GetXaxis()->GetXmax();

	// Total model TF1: samples the cached background histogram plus peak functions
	TF1* fTotal = new TF1(
		"fTotal",
		[fitfcn](double* x, double* par) {
			int bin = fitfcn->hBkg->FindBin(x[0]);
			double bkg = (bin >= 1 && bin <= fitfcn->hBkg->GetNbinsX())
				? fitfcn->hBkg->GetBinContent(bin)
				: 0.;
			return bkg + fitfcn->EvalPeaks(x[0], par);
		},
		xmin, xmax, fitfcn->npar
	);
	fTotal->SetParameters(pf);
	fTotal->SetLineColor(kRed);
	fTotal->SetLineStyle(9);

	TF1* fPeak = new TF1(
		"fPeak",
		[fitfcn](double* x, double* par) {
			return fitfcn->EvalPeaks(x[0], par);
		},
		xmin, xmax, fitfcn->npar
	);
	fPeak->SetParameters(pf);
	fPeak->SetLineColor(kGreen);
	fPeak->SetLineStyle(9);

	fitfcn->hBkg->SetLineColor(kBlue + 2);
	fitfcn->hBkg->SetLineStyle(9);

	// Draw and output
	fTotal->Draw("SAME");
	fPeak->Draw("SAME");
	fitfcn->hBkg->Draw("HIST SAME");
	mycan5->Modified();
	mycan5->Update();
	mycan5->Print("Canvas_5_FIT.eps", "eps");
}



