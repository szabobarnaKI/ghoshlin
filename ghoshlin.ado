*! version 1.4  06dec2026
// program to perform competing risk adjustment on mi set data, 
// according to Geskus method using inverse probability of censoring weights

program define ghoshlin
	version 16.1
	syntax [anything] [if] [in], frame(string asis) failure(string) competing(string) [maxevents(integer 0) keep(varlist fv) matchonly(varlist fv) noEXPandfw CENSStrata(varlist fv)]
	local id="`_dta[st_id]'"
	local tstop="`_dta[st_bt]'"
	// weights declared to stset (fweight, pweight, ...): st_wv holds the weight
	// variable/expression, empty if the data was stset without weights
	local wexp="`_dta[st_wv]'"
	if "`wexp'"=="" local wexp "1"
	// if maxevents is not specified (<=0), change it to more than max observed events (number of rows is always more than max potential events)
	if `maxevents'<=0 local maxevents=_N
	
	capture u_mi_assert_set
	if _rc==0 {
		local mi_set="mi"
	}
	else local mi_set=""
	
	foreach i of local keep {
		assert "`i'"!="tstart"
		assert "`i'"!="tstop"
		assert "`i'"!="event"
		assert "`i'"!="weight_c"
		assert "`i'"!="repid"
	}

	// expandfw is ON by default and only applies to data stset with fweights; for
	// any other data (no weights, pweights, ...) and for mi set data it is
	// ignored. It is switched off with the option noexpandfw.
	// syntax returns noEXPandfw in the macro `expandfw' (option name without "no")
	local doexpand ""
	if "`expandfw'"!="noexpandfw" & "`_dta[st_wt]'"=="fweight" {
		if "`mi_set'"=="mi" {
			di as text "(note: frequency weights are not expanded for mi set data)"
		}
		else local doexpand "1"
	}

	if "`id'"=="" {
		di "You have to stset the data with an id() variable before using ghoshlin."
		error 198
	}
	
	de_factorize `keep', local(keep)
	de_factorize `matchonly', local(matchonly)
	de_factorize `censstrata', local(censstrata)
	local censstrata : list uniq censstrata
	local n_cstrata 1

	gettoken framename replace : frame, parse(", ")
	local replace=subinstr("`replace'"," ","",.)
	local replace=subinstr("`replace'",",","",.)

	if "`replace'"=="replace" {
	    capture frame drop `framename'
	}
	quietly frame
	local currentframe="`r(currentframe)'"
	quietly frame copy `r(currentframe)' `framename'
	quietly frame `framename': {
		if "`in/'"!="" {
			keep `in'
		}
		if "`if/'"!="" {
			keep `if'
		}
		if "`mi_set'"=="mi" {
			mi extract 0, clear
		}
		drop if _st!=1
		
		// only observations that are stset and that should be used are kept
	}

	// censstrata(): number the censoring strata 1, 2, ... (all 1 if the option
	// is not used). The strata have to be nonmissing and constant within subject.
	tempvar cstratum
	local n_csmiss 0
	local n_csvary 0
	local n_st 0
	quietly frame `framename': {
		local n_st=_N
		if "`censstrata'"=="" {
			generate byte `cstratum'=1
		}
		else {
			egen long `cstratum'=group(`censstrata')
			count if `cstratum'==.
			local n_csmiss=r(N)
			sort `id' _t
			count if `cstratum'!=`cstratum'[_n-1] & `id'==`id'[_n-1]
			local n_csvary=r(N)
			summarize `cstratum', meanonly
			if r(N)>0 local n_cstrata=r(max)
		}
	}
	if `n_st'==0 {
		capture frame drop `framename'
		error 2000
	}
	if `n_csmiss'>0 {
		capture frame drop `framename'
		di as error "missing values in censstrata(): `n_csmiss' observation(s) of the st sample"
		exit 416
	}
	if `n_csvary'>0 {
		capture frame drop `framename'
		di as error "variables in censstrata() must be constant within each subject (`id')"
		exit 198
	}

	quietly frame `framename': {
		generate double _old_t=_t
		generate double _old_t0=_t0
		generate _old_fail=(`failure')
		generate double _old_w=(`wexp') // the stset weight (1 if none)
		tempfile keepfile
		quietly save `keepfile'
		
		// create a single row dataset for the last time point, with minimal data kept
		tempname terminal_event time_max time_min failure_event reachmaxevent eventcount time_w wmin wmax

		stgen `eventcount'=count0(`failure') // this contains the number of failures until the actual time interval´s end
		drop if (`eventcount'>`maxevents') | (`eventcount'==`maxevents' & !(`failure'))
		// now only observations up to maxevents number of failures are kept
		stgen `reachmaxevent'=ever(`eventcount'==`maxevents')
		stgen `terminal_event'=ever(`competing')
		stgen double `time_max'=max(_t)
		// entry (left-truncation) time: since gaps within a subject's spells
		// are not a concern by design, the earliest _t0 across a subject's
		// retained spells is that subject's actual stset entry time.
		stgen double `time_min'=min(_t0)
		// a subject's stset weight must be constant over follow-up: it is used
		// both for the weighted censoring distribution and as a multiplier of
		// the redistribution weights
		stgen double `wmin'=min(_old_w)
		stgen double `wmax'=max(_old_w)
		quietly count if `wmin'!=`wmax'
		if r(N)>0 {
			di as error "ghoshlin requires stset weights that are constant within each subject."
			error 198
		}
		generate double `time_w'=_old_w
		generate `failure_event'=.
		replace `failure_event'=(`failure') if `time_max'==_t

		keep if `time_max'==_t
		keep `id' `time_max' `time_min' `time_w' `reachmaxevent' `terminal_event' `failure_event' `cstratum'

		// build the censoring-probability time grid and the inverse-probability-
		// of-censoring weights entirely in Mata (ghoshlin_grid_weights, backed
		// by ghoshlin_calc_ipcw at the bottom of this file): a Kaplan-Meier-type
		// estimator of the censoring distribution that groups subjects by
		// exact, double-precision equality of `time_max' (avoiding the
		// float-precision copy that was the original source of incorrect
		// weights when ties occurred), accounts for left truncation via
		// `time_min', and follows the "event < censor < entry" tie order used
		// by the reference Geskus-redistribution implementation. The grid
		// (columns: time_max, at-risk count, censored count,
		// 1-censored/at-risk, log-IPC increment, censoring stratum; one
		// block of rows per stratum of censstrata()) is kept entirely inside
		// Mata's own workspace (an external Mata matrix, not a Stata
		// matrix and not a temporary frame): with a large number of
		// distinct censoring times, a genuine Stata matrix would be capped
		// by matsize (798 in Stata/IC, 11,000 in SE/MP, regardless of how
		// matsize is set), while a Mata matrix is bounded only by memory.
		ghoshlin_grid_weights `time_max' `time_min' `terminal_event' `failure_event' `time_w' `cstratum'

		// reduce the dataset to subjects who need to remain in the risk set after a terminal event
		keep if `reachmaxevent'==0 & `terminal_event'==1

		// number of synthetic post-terminal-event rows each subject needs,
		// computed directly against the Mata-resident grid in a single Mata
		// pass (ghoshlin_expand_count, backed by ghoshlin_calc_expand_num)
		// instead of one frame switch and risk-set scan per subject.
		tempvar expand_num
		ghoshlin_expand_count `time_max' `cstratum', gen(`expand_num')
		// a terminal event at the very last follow-up time needs no rows
		drop if `expand_num'==0

		// expand and fill in the synthetic rows
		expand =`expand_num'
		sort `id'

		tempvar newgrp
		generate byte `newgrp'=(`id'!=`id'[_n-1])

		// fill tstart/tstop/weight_c for every expanded row in a single Mata
		// pass (ghoshlin_fill_expanded, backed by ghoshlin_store_fill),
		// replacing the previous per-row frlink/frget lookup against a
		// temporary frame and the row-by-row cumulative-sum replace logic.
		// id itself never enters Mata, so it may be numeric or string.
		ghoshlin_fill_expanded `time_max' `expand_num' `newgrp' `cstratum', tstart(tstart) tstop(tstop) weight(weight_c)
		capture mata: ghoshlin_free_grid() // free the Mata-resident grid now that it has been fully consumed
		drop if weight_c==.
		// a subject's redistribution weight is relative to their own censoring
		// probability; multiply by their stset weight (constant per subject)
		replace weight_c=weight_c*`time_w'
		generate double _fw=`time_w' // stset weight, kept for expandfw

		// cleanup
		keep `id' tstart tstop weight_c _fw
		order `id' weight_c tstart tstop
		generate event=0
	}
	
	// add all sub-observations from the original dataset, until the terminal events
	quietly frame `framename': {
		drop if tstart==0
		append using `keepfile', keep(`id' _old_t0 _old_t _old_fail _old_w)
		
		replace tstart=_old_t0 if tstart==.
		replace tstop=_old_t if tstop==.
		replace event=1 if _old_fail==1
		
		drop if tstart==. | tstop==.
		drop _old_t0 _old_t _old_fail
		replace event=0 if event==.
		// original (observed) rows keep their own stset weight; synthetic rows
		// already carry stset weight x censoring-redistribution weight
		replace weight_c=_old_w if weight_c==.
		replace _fw=_old_w if _fw==.
		drop _old_w
	}

	// re-add multiple imputations if needed
	if "`mi_set'"=="mi" {
		// add M imputations
		local imputations=`_dta[_mi_M]'
		quietly frame `framename': {
			mi set flong
			mi set M=`imputations'
		}
	}
	
	// link the new dataset to the original using frlink and add "keep" variables
	preserve // original frame
	// frlink matches on _t, so observations that are not part of the stset
	// sample (_t missing, e.g. excluded by stset's if/exp or by missing times)
	// must be removed from the linked frame; otherwise frlink fails
	quietly drop if _t==.
	quietly frame `framename': {
		if "`keep'"!="" {
			local mi_matching=cond("`mi_set'"=="mi","_mi_m ","")
//			frlink m:1 `id' `mi_matching' tstop, frame(`currentframe' `id' `mi_matching' `tstop') generate(lnk_`currentframe')
			frlink m:1 `id' `mi_matching' tstop, frame(`currentframe' `id' `mi_matching' _t) generate(lnk_`currentframe')
			sort `mi_matching' `id' tstart
			// add all covariates in option "keep", matching each imputation
			frget `keep', from(lnk_`currentframe')
			drop lnk_`currentframe'
		}
	}
	restore

	// fill in gaps in the frlink-ed data, unless the variable is listed in matchonly()
	quietly frame `framename': {
		foreach i of local keep {
		    local tofill=1
		    foreach j of local matchonly {
			    if "`i'"=="`j'" {
				    local tofill=0
					continue, break
				}
			}
			if `tofill'==1 {
				capture confirm numeric variable `i'
				if _rc==0 {
					replace `i'=`i'[_n-1] if `id'==`id'[_n-1] & `i'==.
				}
				else {
					replace `i'=`i'[_n-1] if `id'==`id'[_n-1] & `i'==""
				}
			}
		}
	}
	
	// expandfw: turn every frequency-weighted record into _fw independent copies
	// (one subject each, new cluster variable repid) and leave only the
	// censoring-redistribution weight; otherwise just discard the helper
	local clustvar "`id'"
	quietly frame `framename': {
		if "`doexpand'"!="" {
			capture assert _fw==int(_fw)
			if _rc {
				di as error "expanding frequency weights requires integer weights (see option noexpandfw)."
				error 198
			}
			replace weight_c=weight_c/_fw
			generate long _row=_n
			expand _fw
			bysort _row: generate long _copy=_n
			egen long repid=group(`id' _copy)
			drop _row _copy _fw
			sort repid tstart
		}
		else drop _fw
	}
	if "`doexpand'"!="" local clustvar "repid"

	frame `framename': noisily `mi_set' stset tstop [pw=weight_c], failure(event) enter(tstart)
	di as result "Dataset successfully converted to a Fine & Gray or Ghosh-Lin model into frame `framename'."
	di as result "Database is {it:`mi_set' stset} for the outcome defined by the {it:failure()} option."
	di as result _n "To stset the data for the failure event, use the following code:"
	di as result "{it:`mi_set' stset tstop [pw=weight_c], failure(event==1) enter(tstart)}"
	if "`censstrata'"!="" {
		di as result "Censoring weights were estimated separately in `n_cstrata' strata defined by {it:`censstrata'}."
	}
	if "`doexpand'"!="" {
		di as result "Frequency weights (fweight) were expanded into independent subjects; cluster on {it:repid}."
	}
	di as result `"Do not forget to use {it:"vce(cluster `clustvar')"} or {it:"vce(robust)"} in your regression models!"'
end

program define de_factorize
	syntax [anything(name=factorvars)], local(string asis)
	local factorvars=subinstr("`factorvars'","#"," ",.) // split interactions to separate variables
	local x:word count `factorvars'
	local output=""
	forvalues i=1/`x' {
		local s : word `i' of `factorvars'
		if strpos("`s'",".")!=0 { // factor variable notation found
			local s=substr("`s'",strpos("`s'",".")+1,strlen("`s'")-strpos("`s'","."))
			local output="`output' `s'"
		}
		else local output="`output' `s'"
	}
	c_local `local'="`output'"
end

// ---------------------------------------------------------------------------
// ghoshlin_grid_weights
//
// Computes the censoring-probability time grid used to extend a subject's
// risk set after a terminal/competing event: a Kaplan-Meier-type estimator
// of the censoring distribution (see ghoshlin_calc_ipcw at the bottom of
// this file for the tie-handling and left-truncation details).
//
// Must be called with the per-subject frame (one row per id, containing
// each subject's overall follow-up window and event status) as the current
// frame. It requires six existing variables in that frame: the subject's
// last follow-up time ("time_max"), the subject's stset entry/left-
// truncation time ("time_min"), an indicator for ever having a terminal/
// competing event, the failure-event indicator at that last time, the
// subject's stset weight (fweight/pweight; 1 if unweighted), which enters
// the at-risk and censored counts of the Kaplan-Meier estimator as weighted
// sums instead of head counts, and the censoring stratum (1, 2, ...; all 1
// without censstrata()), within which the estimator is computed.
//
// Stores the grid (columns: time_max, at-risk count, censored count,
// 1-censored/at-risk, log-IPC increment, stratum) into the external Mata matrix
// ghoshlin__grid (via ghoshlin_store_grid at the bottom of this file) -
// deliberately never as a Stata matrix (st_matrix() results are capped by
// matsize - 798 in Stata/IC, 11,000 in SE/MP - which a large number of
// distinct censoring times could exceed) and never as a temporary frame.
// ghoshlin_expand_count and ghoshlin_fill_expanded read it back directly
// from Mata; ghoshlin__grid is dropped again once ghoshlin_fill_expanded
// has consumed it (see the main ghoshlin program).
// ---------------------------------------------------------------------------
program define ghoshlin_grid_weights
	syntax varlist(min=6 max=6)
	tokenize `varlist'
	local timevar  `1'
	local entryvar `2'
	local termvar  `3'
	local failvar  `4'
	local wvar     `5'
	local strvar   `6'

	mata: ghoshlin_store_grid(st_data(.,"`timevar'"), st_data(.,"`entryvar'"), st_data(.,"`termvar'"), st_data(.,"`failvar'"), st_data(.,"`wvar'"), st_data(.,"`strvar'"))
end

// ---------------------------------------------------------------------------
// ghoshlin_expand_count
//
// For each subject in the current frame, counts how many grid points in
// the Mata-resident grid (ghoshlin__grid, set by ghoshlin_grid_weights),
// in the subject's own censoring stratum, lie strictly after that
// subject's own exit time - i.e. how many synthetic
// risk-set-extension rows expand() should create for them. Done as a single
// Mata pass over the grid (ghoshlin_calc_expand_num at the bottom of this
// file), rather than one frame switch and risk-set scan per subject.
// ---------------------------------------------------------------------------
program define ghoshlin_expand_count
	syntax varlist(min=2 max=2), gen(string)
	tokenize `varlist'
	local timevar `1'
	local strvar  `2'

	quietly generate double `gen'=.
	mata: st_store(., "`gen'", ghoshlin_calc_expand_num_ext(st_data(.,"`timevar'"), st_data(.,"`strvar'")))
end

// ---------------------------------------------------------------------------
// ghoshlin_fill_expanded
//
// Fills tstart/tstop/weight_c for every synthetic post-terminal-event row
// created by expand(). Must be called after expand() and sort(id), with
// four existing variables: each row's own subject-level exit time
// (duplicated across the expansion by expand()), that subject's
// ghoshlin_expand_count() result (also duplicated), a 0/1 flag marking
// the first row of each subject's block (e.g. id!=id[_n-1]) - this avoids
// ever comparing id itself inside Mata, so id may be numeric or string -
// and the subject's censoring stratum.
//
// Computes, in a single Mata pass (ghoshlin_store_fill at the bottom of
// this file) against the Mata-resident grid (ghoshlin__grid), each row's
// position in the grid from its rank within its subject's block, replacing
// the previous per-row frlink/frget lookup against a temporary frame and
// the row-by-row cumulative-sum replace logic.
// ---------------------------------------------------------------------------
program define ghoshlin_fill_expanded
	syntax varlist(min=4 max=4), tstart(string) tstop(string) weight(string)
	tokenize `varlist'
	local timevar   `1'
	local expandvar `2'
	local newgrpvar `3'
	local strvar    `4'

	quietly generate double `tstart'=.
	quietly generate double `tstop'=.
	quietly generate double `weight'=.
	mata: ghoshlin_store_fill_ext(st_data(.,"`timevar'"), st_data(.,"`expandvar'"), st_data(.,"`newgrpvar'"), st_data(.,"`strvar'"), "`tstart'", "`tstop'", "`weight'")
end

mata:
// Kaplan-Meier estimator of the censoring distribution, evaluated at every
// distinct subject-level exit time ("time_max"), with left truncation: a
// subject only counts toward the risk set from its own stset entry time
// ("time_min") onward, matching the follow-up window actually declared to
// stset (enter()/id()), rather than assuming everyone is at risk from t=0.
// Returns a k x 5 matrix with columns (time_max, number at risk, number
// censored, 1 - censored/at risk, log of that quantity), one row per
// distinct time at which someone was purely censored, plus boundary rows at
// t=0 and t=maxfup.
//
// Ties are handled by construction, following the same convention as the
// reference "Geskus redistribution" implementation for this class of model
// (R's survival::finegray, which cites Geskus 2011 - the method this file's
// own header already names): at a shared timestamp, a subject's own
// failure/terminal event is treated as occurring just before that instant,
// so it is removed from the censoring risk set there, while censoring at
// that same instant is treated as occurring after any such event, so
// censored subjects still count in both the risk set and the numerator at
// that time, and a subject entering exactly at that instant is not yet
// counted in the risk set there ("event < censor < entry", per finegray's
// own documentation of this tie order). Subjects sharing an identical
// time_max value are grouped and their at-risk/censored counts computed
// together in one comparison, rather than through hand-built interval
// boundaries that depended on prior deduplication of a value copied at a
// different numeric precision (the source of the original tie bug).
//
// Weights: `w' is each subject's stset weight. The number at risk and the
// number censored are weighted sums (for an fweight this is identical to
// repeating each subject w times; for a pweight it is the weighted
// Kaplan-Meier estimator of the censoring distribution).
real matrix ghoshlin_calc_ipcw(real colvector t, real colvector entry,
                                real colvector term, real colvector fail,
                                real colvector w, real scalar maxfup)
{
	real colvector cens, ut, natrisk, ncens, invp, lnipc, keepidx, entered
	real scalar    k, i

	cens = (term :== 0) :& (fail :== 0) // subjects with neither a terminal nor a failure event at time_max are purely censored

	ut = uniqrows(t) // sorted, unique subject-level exit times
	if (rows(ut)==0 | ut[1] != 0)     ut = 0 \ ut
	if (ut[rows(ut)] != maxfup)       ut = ut \ maxfup
	ut = uniqrows(ut) // re-dedup in case 0 or maxfup already occurred

	k = rows(ut)
	natrisk = J(k,1,.)
	ncens   = J(k,1,.)
	invp    = J(k,1,.)
	lnipc   = J(k,1,.)

	for (i=1; i<=k; i++) {
		// at risk of censoring at ut[i]: entered strictly before ut[i] (an
		// entry exactly at ut[i] has not happened yet, per "entry" last in
		// the tie order), and either still under observation past ut[i], or
		// exiting exactly at ut[i] via pure censoring (a same-time
		// failure/terminal event has already left the risk set, per
		// "event" first in the tie order)
		entered    = (entry :< ut[i])
		natrisk[i] = sum(w :* (entered :& ((t :> ut[i]) :| ((t :== ut[i]) :& cens))))
		ncens[i]   = sum(w :* (entered :& (t :== ut[i]) :& cens)) // weighted number purely censored exactly at ut[i]
		if (natrisk[i] > 0) {
			invp[i]  = 1 - ncens[i]/natrisk[i]
			lnipc[i] = ln(invp[i])
		}
		else {
			// nobody has (strictly) entered the risk set yet at this
			// boundary time - always true at the forced t=0 row (entry < 0
			// is never true), and possibly elsewhere under left truncation;
			// there is no one to censor, so the weight does not change
			invp[i]  = 1
			lnipc[i] = 0
		}
	}

	// keep only rows where the weight actually changes, plus the two
	// boundary rows (t=0 anchors cumulation, t=maxfup bounds the risk-set
	// expansion after a terminal event)
	keepidx = selectindex((ncens :> 0) :| (ut :== 0) :| (ut :== maxfup))

	return ((ut[keepidx], natrisk[keepidx], ncens[keepidx], invp[keepidx], lnipc[keepidx]))
}

// Removes the external grid matrix (rmexternal() is the documented way to
// delete an external global from within Mata; it is silent if it does not exist).
void ghoshlin_free_grid()
{
	(void) rmexternal("ghoshlin__grid")
}

// Computes the grid via ghoshlin_calc_ipcw (maxfup taken as max(t), so it
// never needs to be passed through a syntax-parsed Stata option) and stores
// it into the external Mata matrix ghoshlin__grid, where it stays entirely
// inside Mata's own workspace rather than becoming a Stata matrix (whose
// size ghoshlin_calc_ipcw's own row count - one per distinct censoring
// time - could exceed matsize for a dataset with many distinct event
// times) or a temporary frame. "external" makes ghoshlin__grid persist
// across separate mata: blocks within the same Stata session, so
// ghoshlin_calc_expand_num_ext and ghoshlin_store_fill_ext (below) can read
// back whatever this call last stored.
void ghoshlin_store_grid(real colvector t, real colvector entry,
                          real colvector term, real colvector fail,
                          real colvector w, real colvector s)
{
	external real matrix ghoshlin__grid
	real matrix    grid, g, sel
	real colvector codes
	real scalar    j, maxfup

	// one Kaplan-Meier estimator per censoring stratum, stacked by ascending
	// stratum code (column 6). Every block runs to the overall last follow-up
	// time, not the stratum's own: a subject with a terminal event stays in
	// the (pooled) risk set with weight G_s(t)/G_s(X) for as long as G_s(t)>0.
	// If the stratum's last exit is an event, G_s is carried forward from there;
	// if it is a censoring, G_s drops to 0 there and the subject's later rows
	// get a missing weight and are dropped.
	maxfup = max(t)
	codes  = uniqrows(s)
	grid   = J(0, 6, .)
	for (j=1; j<=rows(codes); j++) {
		sel  = selectindex(s :== codes[j])
		g    = ghoshlin_calc_ipcw(t[sel], entry[sel], term[sel], fail[sel], w[sel], maxfup)
		grid = grid \ (g, J(rows(g), 1, codes[j]))
	}
	ghoshlin__grid = grid
}

// Counts, for each subject's own exit time in `t', how many grid points in
// `ut' (sorted ascending) lie strictly after it - the number of synthetic
// risk-set-extension rows that subject needs. A plain Mata loop over
// subjects, each iteration a vectorized comparison against the (typically
// much shorter) grid vector - no frame switching and no per-subject Stata
// command dispatch, unlike the loop this replaces.
real colvector ghoshlin_calc_expand_num(real colvector t, real colvector ut)
{
	real scalar k, i, m
	real colvector en

	k = rows(ut)
	m = rows(t)
	en = J(m,1,.)
	for (i=1; i<=m; i++) {
		en[i] = k - sum(ut :<= t[i])
	}
	return(en)
}

// Reads back the grid from ghoshlin__grid (set by ghoshlin_store_grid) and
// delegates to ghoshlin_calc_expand_num, one censoring stratum at a time, so
// the Stata-side ghoshlin_expand_count subroutine never has to touch the
// grid directly.
real colvector ghoshlin_calc_expand_num_ext(real colvector t, real colvector s)
{
	external real matrix ghoshlin__grid
	real colvector en, ut, code
	real matrix    info, sel // sel may be 0x0, so not a colvector
	real scalar    j

	en   = J(rows(t), 1, .)
	ut   = ghoshlin__grid[.,1]
	code = ghoshlin__grid[.,6]
	info = panelsetup(code, 1)
	for (j=1; j<=rows(info); j++) {
		sel = selectindex(s :== code[info[j,1]])
		if (length(sel)>0) {
			en[sel] = ghoshlin_calc_expand_num(t[sel], panelsubmatrix(ut, j, info))
		}
	}
	return(en)
}

// Fills tstart/tstop/weight_c for every row produced by expand() +
// sort(id). `t' is each row's own subject-level exit time (constant within
// a subject's block), `en' that subject's expand count (also constant
// within the block), `newgrp' a 0/1 flag marking the first row of each
// block. Each subject's block of rows corresponds, in order, to the grid
// points of their own censoring stratum strictly after their own exit time
// (`last' is, per row, the position of that stratum's last grid point); this walks that
// correspondence with a running rank-within-block and a running cumulative
// log-IPC sum, replacing the previous per-row frlink/frget lookup and
// cum_log_ipc replace logic.
void ghoshlin_store_fill(real colvector t, real colvector en, real colvector newgrp,
                          real colvector last, real colvector ut, real colvector lnipc,
                          string scalar tstartname, string scalar tstopname,
                          string scalar weightname)
{
	real scalar n, i, rank, gidx, csum
	real colvector tstart_out, tstop_out, weight_out

	n = rows(t)
	tstart_out = J(n,1,.)
	tstop_out  = J(n,1,.)
	weight_out = J(n,1,.)

	rank = 0
	csum = 0
	for (i=1; i<=n; i++) {
		if (newgrp[i]) rank = 1
		else           rank = rank + 1

		gidx = last[i] - en[i] + rank // this row's position in the grid

		// Ghosh & Lin (2002) weight G(t)/G(X) with left-continuous G: for a
		// row (a,b] it is the product of the censoring factors at grid
		// points s with X <= s <= a, i.e. it INCLUDES the factor at the
		// subject's own exit time X and EXCLUDES the factor at the row's
		// end b
		if (rank==1) {
			tstart_out[i] = t[i]
			csum = 0
			if (gidx>1) if (ut[gidx-1]==t[i]) csum = lnipc[gidx-1]
		}
		else {
			tstart_out[i] = ut[gidx-1]
			csum = csum + lnipc[gidx-1]
		}
		tstop_out[i]  = ut[gidx]
		weight_out[i] = exp(csum)
	}

	st_store(., tstartname, tstart_out)
	st_store(., tstopname,  tstop_out)
	st_store(., weightname, weight_out)
}

// Reads back the grid's time and log-IPC columns from ghoshlin__grid (set
// by ghoshlin_store_grid) and delegates to ghoshlin_store_fill, so the
// Stata-side ghoshlin_fill_expanded subroutine never has to touch the grid
// directly.
void ghoshlin_store_fill_ext(real colvector t, real colvector en, real colvector newgrp,
                              real colvector s, string scalar tstartname, string scalar tstopname,
                              string scalar weightname)
{
	external real matrix ghoshlin__grid
	real colvector last, code
	real matrix    info, sel // sel may be 0x0, so not a colvector
	real scalar    j

	last = J(rows(t), 1, .)
	code = ghoshlin__grid[.,6]
	info = panelsetup(code, 1)
	for (j=1; j<=rows(info); j++) {
		sel = selectindex(s :== code[info[j,1]])
		if (length(sel)>0) last[sel] = J(length(sel), 1, info[j,2])
	}

	ghoshlin_store_fill(t, en, newgrp, last, ghoshlin__grid[.,1], ghoshlin__grid[.,5], tstartname, tstopname, weightname)
}
end
