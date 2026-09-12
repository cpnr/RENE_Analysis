#include <TGraph.h>       
#include <TMultiGraph.h>  
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TH1.h>          
#include <TH2.h>          
#include <TStyle.h>       
#include <TCanvas.h>      
#include <TLine.h>        

void legend_label_format(TLegend *legend) {
	legend->SetTextFont(132);
	legend->SetBorderSize(0);
	legend->SetFillStyle(0);
}

void hist2d_label_format(TH2D* h){

	h->GetXaxis()->CenterTitle(true);                      
	h->GetXaxis()->SetLabelFont(132);                       
	h->GetXaxis()->SetTitleFont(132);                       
	h->GetYaxis()->CenterTitle(true);                      
	h->GetYaxis()->SetLabelFont(132);                       
	h->GetYaxis()->SetTitleFont(132);
	h->GetZaxis()->CenterTitle(true);                      
	h->GetZaxis()->SetLabelFont(132);                       
	h->GetZaxis()->SetTitleFont(132);


}
void hist_label_format(TH1D* h){

	h->GetXaxis()->CenterTitle(true);                      
	h->GetXaxis()->SetLabelFont(132);                       
	h->GetXaxis()->SetTitleFont(132);                       
	h->GetYaxis()->CenterTitle(true);                      
	h->GetYaxis()->SetLabelFont(132);                       
	h->GetYaxis()->SetTitleFont(132);

}

void hist_label_format_v2(TH1D* h){

	h->GetXaxis()->CenterTitle(true);                      
	h->GetXaxis()->SetLabelFont(132);                       
	h->GetXaxis()->SetTitleFont(132);                       
	h->GetYaxis()->CenterTitle(true);                      
	h->GetYaxis()->SetLabelFont(132);                       
	h->GetYaxis()->SetTitleFont(132);

}

void mgraph_label_format(TMultiGraph* mg){

	mg->GetXaxis()->CenterTitle(true);                      
	mg->GetXaxis()->SetLabelFont(132);                       
	mg->GetXaxis()->SetTitleFont(132);                       
	mg->GetYaxis()->CenterTitle(true);                      
	mg->GetYaxis()->SetLabelFont(132);                       
	mg->GetYaxis()->SetTitleFont(132);

}
void graph_label_format(TGraph* g){

	g->GetXaxis()->CenterTitle(true);                      
	g->GetXaxis()->SetLabelFont(132);                       
	g->GetXaxis()->SetTitleFont(132);                       
	g->GetYaxis()->CenterTitle(true);                      
	g->GetYaxis()->SetLabelFont(132);                       
	g->GetYaxis()->SetTitleFont(132);

}

void Egraph_label_format(TGraphErrors* g){

	g->GetXaxis()->CenterTitle(true);                      
	g->GetXaxis()->SetLabelFont(132);                       
	g->GetXaxis()->SetTitleFont(132);                       
	g->GetYaxis()->CenterTitle(true);                      
	g->GetYaxis()->SetLabelFont(132);                       
	g->GetYaxis()->SetTitleFont(132);

}
