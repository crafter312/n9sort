#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include <TH1.h>
#include <TMath.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

// Custom fit struct to use with ROOT::Fit::Fitter
// This way, the background histogram can be filled
// once at the beginning of each iteration and then
// simply sampled for every point in that iteration.
struct BkgdFitFCN {
	const TH1* hData;            // histogram to be fit
	TTree* tmix;                 // tree holding mixed events for background
	TH1D* hBkg;                  // histogram to hold event mixing background
	std::vector<double> lastPar; // vector of last iteration's parameters
	double avgmin, avgmax;       // min and max of window to be used to calculate average amplitude of background
	std::string clusterErel;     // The name of the branch holding the Erel value for the decay path cluster (i.e. 11N, 8C, and so on)

	const int npar = 6;     // adjust to match total expected parameter count

	BkgdFitFCN(TH1* data, TTree* tree, double min, double max, string erelName)
		: hData(data), tmix(tree), avgmin(min), avgmax(max), clusterErel(erelName) {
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
		TTreeReaderValue<double> Erel_11NRV(reader, clusterErel.c_str());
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
			std::cout << "WARNING: invalid background amplitude " << refHeight << " inside region [" << b1 << ", " << b2 << "] for params" << std::endl;
			std::cout << "par[0]: " << par[0] << ", par[1]: " << par[1] << ", par[2]: " << par[2] << ", par[3]: " << par[3] << ", par[4]: " << par[4] << ", par[5]: " << par[5] << std::endl;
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
		if (std::vector<double>(par, par + npar) != lastPar) {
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
