#ifndef Det_H
#define Det_H

/* Nicolas Dronchi 2022_04_04
 * Class written to handle all specifics of the Gobbi array
 * such as communicating with HINP, calibrations, checking
 * for charge sharing in neighbor calculating geometry.
 * 
 * Modified by Henry Webb (h.s.webb@wustl.edu), August 2025
 * Replaces use of HINP class for unpacking with Input class
 * for reading values from a SpecTcl-generated ROOT file.
 * This essentially offloads the work of unpacking to SpecTcl,
 * leaving this code to only do the analysis work.
 * 
 * Modified by Henry Webb (h.s.webb@wustl.edu) and Johnathan
 * Phillips (j.s.phillips@wustl.edu) March 2026 for experiment
 * at TAMU Cyclotron Institute.
 * 
 * Modified by Henry Webb (h.s.webb@wustl.edu) April 2026 for
 * 9N FRIB experiment. Renamed to `Det` to match other sort
 * code versions, Gobbi functionality moved to dedicated
 * Gobbi class(s).
 */

#include "calibrate.h"
#include "correl2.h"
//#include "OldGobbi.h"
#include "Gobbi28.h"
#include "histo.h"
#include "Input.h"
#include "solution.h"
#include "SortConfig.h"
#include "telescope.h"
#include "wood.h"

#include <atomic>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <string>

class Det {

public:
	Det(Input& in, histo& hist, SortConfig& config, size_t run, std::atomic<size_t>& nEvtSelected, std::mutex& ofileMutex, std::ofstream& testOut);
	~Det();

	void analyze();

	float getEnergy(int board, int chan, int Ehigh);

	// Output for single particle events (calibrations and whatnot)
	//void corr_p();
	//void corr_a();

	//std::unique_ptr<wood> p_out;
	//std::unique_ptr<wood> a_out;

	// Output for reconstructed decay channels
	void corr_4He();
	void corr_5He();
	void corr_6He();
	void corr_5Li();
	void corr_6Li();
	void corr_7Li();
	void corr_6Be();
	void corr_7Be();
	void corr_8Be();
	void corr_9B();
	void corr_8C();
	void corr_10C();
	void corr_12C();
	void corr_9N();
	void corr_11N();
	void corr_12O();
	void corr_13O();

	// Each decay channel should have its own wood object instance in
	// the form of a unique pointer so that initialization can be done
	// in the constructor.
	std::unique_ptr<wood> He4_pt;
	std::unique_ptr<wood> He4_dd;
	std::unique_ptr<wood> He5_dt;
	std::unique_ptr<wood> He6_tt;
	std::unique_ptr<wood> Li5_pa;
	std::unique_ptr<wood> Li5_dHe3;
	std::unique_ptr<wood> Li6_da;
	std::unique_ptr<wood> Li7_ta_bad;
	std::unique_ptr<wood> Li7_pHe6;
	std::unique_ptr<wood> Li7_ta;
	std::unique_ptr<wood> Be6_ppa;
	std::unique_ptr<wood> Be7_He3a;
	std::unique_ptr<wood> Be7_pLi6;
	std::unique_ptr<wood> Be8_aa;
	std::unique_ptr<wood> Be8_pLi7;
	std::unique_ptr<wood> Be8_pta;
	std::unique_ptr<wood> Li7_ta_fake; // missing the p
	std::unique_ptr<wood> B9_paa;
	std::unique_ptr<wood> C8_4pa;
	std::unique_ptr<wood> C10_2p2a;
	std::unique_ptr<wood> C12_3a;
	std::unique_ptr<wood> N9_5pa;
	std::unique_ptr<wood> N11_3p2a;
	std::unique_ptr<wood> O12_4p2a;
	std::unique_ptr<wood> O13_3pd2a;

	histo& Histo;
	//OldGobbi gobbi;
	Gobbi28 gobbi;
	correl2 Correl;

	double Targetdist;      // cm
	double TargetThickness; // mg/cm^2
	size_t hinpboards;      // total number of HINP boards used
	size_t hinpchans;       // number of channels per HINP board (should always be 32)
	size_t runnum;
	size_t goodMult;
	
	// Record particle combinations, start with most important
	size_t a_p{0};
	size_t a_pp{0};
	size_t a_ppp{0};
	size_t a_pppp{0};
	size_t a_ppppp{0};
	size_t aa_pppp{0};
	size_t aa_3He{0};
	
	// Other counters
	size_t pidSkipped{0};

private:
	const Input::GobbiInput& input;
	const Input::TDCInput& input_tdc;

};


#endif
