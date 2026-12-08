#ifndef VETO_STRUCT_H
#define VETO_STRUCT_H

struct VetoEventID {
	int    _event_num;
	int    _subrun_id;
	double _timestamp;        

	bool   _is_muon;          
	int    _veto_multiplicity;
	int    _fired_panel_id;   
	double _total_sadc_charge;
};

#endif
