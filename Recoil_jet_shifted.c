#include <TFile.h>
#include <TH1.h>
#include <TF1.h>
#include <TH2.h>
#include <TH3.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TString.h>

#include <iostream>
#include <vector>

using namespace std;


// ============================================================
// Nastaveni histogramu
// ============================================================

void SetH(TH1* h, TString x, TString y)
{
    h->GetXaxis()->SetTitleSize(0.05);
    h->GetYaxis()->SetTitleSize(0.05);

    h->GetXaxis()->SetLabelSize(0.04);
    h->GetYaxis()->SetLabelSize(0.04);

    h->GetXaxis()->SetTitle(x);
    h->GetYaxis()->SetTitle(y);
}


// ============================================================
// Nastaveni canvasu
// ============================================================

void SetCanvas(TCanvas* c)
{
    c->SetRightMargin(0.05);
    c->SetBottomMargin(0.12);
    c->SetLeftMargin(0.15);
    c->SetTopMargin(0.05);

    c->SetTicky();
    c->SetTickx();
}


// ============================================================
// Centrality
// ============================================================

struct centr
{
    centr(
        int C1,
        int C2,
        double F1,
        double F2
    )
    {
        c1 = C1;
        c2 = C2;
        f1 = F1;
        f2 = F2;
    }

    int c1;
    int c2;

    double f1;
    double f2;
};


// ============================================================
// Posun jet pT spektra
//
// pT_shifted = pT_corr - DeltaRho * <Ajet>
// ============================================================

TH1D* ShiftJetSpectrum(
    TH1D* h,
    double deltaPt,
    TString name
)
{
    TH1D* hShifted = (TH1D*)h->Clone(name);

    hShifted->Reset("ICES");
    hShifted->SetDirectory(0);
    hShifted->Sumw2();


    for (int bin = 1; bin <= hShifted->GetNbinsX(); bin++) {

        double pt = hShifted->GetBinCenter(bin);

        // pT_new = pT_old + deltaPt
        //
        // proto hodnotu v novem bode pt bereme
        // z puvodniho histogramu v pt - deltaPt

        double oldPt = pt - deltaPt;

	//mimo rozsah
        if (
            oldPt < h->GetXaxis()->GetXmin() ||
            oldPt > h->GetXaxis()->GetXmax()
        )
            continue;


        double content = h->Interpolate(oldPt);

        hShifted->SetBinContent(
            bin,
            content
        );
        hShifted->SetBinError(
            bin,
            sqrt(content)
        );
    }


    return hShifted;
}


// ============================================================
// Hlavni funkce
// ============================================================

void Recoil_jet_shifted()
{

    vector<centr> cent;

    cent.push_back(
        centr(0, 10, 2.31024, 25.0)
    );

    cent.push_back(
        centr(20, 40, 0.996611, 1.74896)
    );

    cent.push_back(
        centr(50, 100, 0.0, 0.734704)
    );


    TFile* file = TFile::Open(
        "LHC25ae_pass2_train753388/AnalysisResults.root"
    );


    if (!file || file->IsZombie()) {

        cout << "Chyba: nelze otevrit soubor."
             << endl;

        return;
    }




    // --------------------------------------------------------
    // Corrected recoil jet pT
    // x = scaled FT0M
    // y = corrected jet pT
    // --------------------------------------------------------

    TH2F* hJetRef = (TH2F*)file->Get(
        "recoil-jets/hScaledFT0M_Recoil_JetPt_Corr_TTRef"
    );

    TH2F* hJetSig = (TH2F*)file->Get(
        "recoil-jets/hScaledFT0M_Recoil_JetPt_Corr_TTSig"
    );

    // --------------------------------------------------------

    TH2F* hNTrigFT0M = (TH2F*)file->Get(
        "recoil-jets/hScaledFT0M_Ntrig"
    );




    gStyle->SetOptTitle(0);
    gStyle->SetOptStat(0);



    TFile* fout = new TFile("RawDeltaRecoil.root", "Recreate");





    for (unsigned int i = 0; i < cent.size(); i++) {


        double minFT0M = cent[i].f1;
        double maxFT0M = cent[i].f2;



        // ----------------------------------------------------
        // FT0M biny pro jet histogram



        int minBinJetSig = hJetSig->GetXaxis()->FindBin(
            minFT0M + 1e-5
        );

        int maxBinJetSig = hJetSig->GetXaxis()->FindBin(
            maxFT0M - 1e-5
        );





        TH1D* jetSig = hJetSig->ProjectionY(
            Form(
                "jetSig_%d_%d",
                cent[i].c1,
                cent[i].c2
            ),
            minBinJetSig,
            maxBinJetSig
        );
        
        

        jetSig->SetDirectory(0);
        
        
        //Vysledne spektra byly velmi husta, rebinuju


        /*float bin = 10.0;
        cout << jetRef->GetBinContent(jetRef->FindBin(bin)) << " error:........................................."
             << pow(jetRef->GetBinError(jetRef->FindBin(bin)), 2) << endl;*/
        //cout << jetSig->GetBinWidth(jetSig->FindBin(20))<< "ggggggggggggggggggggggggggggggggggggg" << endl;

        // Shift TT[5,7]
        
        
        
        
        TH1D* jetRefShifted = (TH1D*)file->Get(Form(
        "recoil-jets/hEA_Perc_%d_%d_Recoil_JetPt_Corr_RhoShifted_TTRef",
        cent[i].c1,
        cent[i].c2)
        );
        
        
        
        int minBinTrigRef =
            hNTrigFT0M->GetXaxis()->FindBin(
                minFT0M + 1e-5
            );

        int maxBinTrigRef =
            hNTrigFT0M->GetXaxis()->FindBin(
                maxFT0M - 1e-5
            );


        int minBinTrigSig =
            hNTrigFT0M->GetXaxis()->FindBin(
                minFT0M + 1e-5
            );

        int maxBinTrigSig =
            hNTrigFT0M->GetXaxis()->FindBin(
                maxFT0M - 1e-5
            );


        double nTrigRef =
            hNTrigFT0M->Integral(
                minBinTrigRef,
                maxBinTrigRef,1,1
            );


        double nTrigSig =
            hNTrigFT0M->Integral(
                minBinTrigSig,
                maxBinTrigSig,2,2
            );


        cout << endl;
        cout << "==================================" << endl;

        cout
            << "Centralita: "
            << cent[i].c1
            << "-"
            << cent[i].c2
            << " %"
            << endl;

            
            

            
        cout
            << "NJet RefShifted = "
            << jetRefShifted->Integral()
            << endl;

        cout
            << "NJet Sig = "
            << jetSig->Integral()
            << endl;


        // ----------------------------------------------------
        // Normalizace
        jetRefShifted->Rebin(40);
        jetSig->Rebin(40);

        cout << "sirka binu jSig   "<< jetSig->GetBinWidth(10) <<endl;


        if (nTrigRef > 0) {

            jetRefShifted->Scale(1.0 / nTrigRef, "width");
        }


        if (nTrigSig > 0) {

            jetSig->Scale(1.0 / nTrigSig, "width");
        }
        
        //continue;



        cout
            << "Ntrig Ref = "
            << nTrigRef
            << endl;

        cout
            << "Ntrig Sig = "
            << nTrigSig
            << endl;
            
            
            


        cout << "==================================" << endl;


        // TT [10,18]

        jetSig->SetLineColor(kRed);
        jetSig->SetLineWidth(1);


        // TT [5,7] shifted

        jetRefShifted->SetLineColor(kBlue);
        jetRefShifted->SetLineWidth(1);




        SetH(
            jetSig,
            "#it{p}_{T,jet}^{corr} (GeV/#it{c})",
            "1/#it{N}_{trig} d#it{N}_{jet}/d#it{p}_{T,jet}"
        );


        TCanvas* c = new TCanvas(
            Form(
                "cJet_%d_%d",
                cent[i].c1,
                cent[i].c2
            ),
            Form(
                "jetSpectrumOO%d_%dcent",
                cent[i].c1,
                cent[i].c2
            ),
            700,
            500
        );


        SetCanvas(c);

        c->SetLogy();



        jetSig->Draw("P");

        jetRefShifted->Draw("P SAME");



        TLegend* leg = new TLegend(
            0.50,
            0.70,
            0.90,
            0.90
        );


        leg->SetTextSize(0.035);
        leg->SetFillStyle(0);
        leg->SetBorderSize(0);


        leg->AddEntry(
            (TObject*)0,
            Form(
                "OO #sqrt{s_{NN}} = 5.36 TeV %d-%d %%",
                cent[i].c1,
                cent[i].c2
            ),
            ""
        );


        leg->AddEntry(
            jetSig,
            "TT [10, 18]",
            "lep"
        );


        leg->AddEntry(
            jetRefShifted,
            "TT [5, 7] shifted",
            "lep"
        );


        leg->Draw();
        
        
        ///////////////////////////////////////////////////////////////
        //Podil TT10-18/TT5-7
        
        
        TH1D* ratio = (TH1D*)jetSig->Clone(
            Form(
                "ratioJet_%d_%d",
                cent[i].c1,
                cent[i].c2
            )
        );

        ratio->SetDirectory(0);


        ratio->Divide(jetRefShifted);

        // ============================================================
        // Fit konstantou v oblasti pT < 0

        double plotMin = ratio->GetXaxis()->GetXmin();

        double fitMin  = -3.0;
        double fitMax = -1.0;

        if (i == 1) {
            fitMin = -2.0;
            fitMax = -0.5;
        } else if (i == 2) {
            fitMin = -1.0;
            fitMax = 0.0;
        }




        TF1* fitCref = new TF1(
            Form("fitCref_%d_%d", cent[i].c1, cent[i].c2),
            "[0]",
            fitMin,
            fitMax
        );

        fitCref->SetParameter(0, 1.0);


        ratio->Fit(fitCref, "RQ");

        double cRef = fitCref->GetParameter(0);
        double cRefError = fitCref->GetParError(0);


        fitCref->SetRange(fitMin, fitMax);

        cout << "c_ref = " << cRef << " +/- " << cRefError << endl;



        ratio->SetLineColor(kRed);

        ratio->SetLineWidth(1);



        SetH(
            ratio,
            "#it{p}_{T,jet}^{corr} (GeV/#it{c})",
            "TT [10,18] / TT [5,7] shifted"
        );


        ratio->GetYaxis()->SetRangeUser(
            0.0,
            2.0
        );





        TCanvas* cRatio = new TCanvas(
            Form(
                "cRatioJet_%d_%d",
                cent[i].c1,
                cent[i].c2
            ),
            Form(
                "jetRatioOO%d_%dcent",
                cent[i].c1,
                cent[i].c2
            ),
            700,
            500
        );


        SetCanvas(cRatio);


        ratio->GetXaxis()->SetRangeUser(-4.5,2);
        ratio->Draw("P");


        fitCref->SetLineColor(kBlue);
        fitCref->SetLineWidth(2);
        fitCref->Draw("SAME");


        TLegend* legRatio = new TLegend(
            0.55,
            0.78,
            0.90,
            0.90
        );

        legRatio->SetTextSize(0.035);
        legRatio->SetFillStyle(0);
        legRatio->SetBorderSize(0);


        legRatio->AddEntry(
            (TObject*)0,
            Form(
                "OO #sqrt{s_{NN}} = 5.36 TeV %d-%d %%",
                cent[i].c1,
                cent[i].c2
            ),
            ""
        );


        legRatio->AddEntry(
            ratio,
            "TT [10,18] / TT [5,7] shifted",
            "lep"
        );

        legRatio->AddEntry(
            fitCref,
            Form(
                "c_{ref} = %.3f #pm %.3f",
                cRef,
                cRefError
            ),
            "l"
        );


        legRatio->Draw();

        TLine* lineOne = new TLine(
            -20.0,
            1.0,
            100.0,
            1.0
        );

        lineOne->SetLineStyle(2);
        lineOne->SetLineColor(kGray + 2);

        lineOne->Draw("SAME");






        // ============================================================
        // Delta recoil
        //
        // Delta_recoil = TT[10,18]
        //              - c_ref * TT[5,7]_shifted

        TH1D* deltaRecoil = (TH1D*)jetSig->Clone(
            Form(
                "deltaRecoil_%d_%d",
                cent[i].c1,
                cent[i].c2
            )
        );

        deltaRecoil->SetDirectory(0);


        // ------------------------------------------------------------
        // Odecteni c_ref * referencniho spektra

        deltaRecoil->Add(
            jetRefShifted,
            -cRef
        );

        fout->cd();
        deltaRecoil->Write();

        // ============================================================
        // Styly
        // ============================================================

        // Signal TT [10,18]
        jetSig->SetLineColor(kRed);
        jetSig->SetLineWidth(1);


        // Shifted reference TT [5,7]
        jetRefShifted->SetLineColor(kBlue);
        jetRefShifted->SetLineWidth(1);


        // Delta recoil
        deltaRecoil->SetLineColor(kBlack);
        deltaRecoil->SetLineWidth(1);


        // ============================================================
        // Osy
        // ============================================================

        SetH(
            jetSig,
            "#it{p}_{T,jet}^{corr} (GeV/#it{c})",
            "1/#it{N}_{trig} d#it{N}_{jet}/d#it{p}_{T,jet}"
        );


        // ============================================================
        // Canvas
        // ============================================================

        TCanvas* cDelta = new TCanvas(
            Form(
                "cDeltaRecoil_%d_%d",
                cent[i].c1,
                cent[i].c2
            ),
            Form(
                "deltaRecoilOO%d_%dcent",
                cent[i].c1,
                cent[i].c2
            ),
            700,
            500
        );

        TH1D* jetRefScaled = (TH1D*)jetRefShifted->Clone(
            Form(
                "jetRefScaled_%d_%d",
                cent[i].c1,
                cent[i].c2
            )
        );


        jetRefScaled->SetDirectory(0);

        jetRefScaled->Scale(cRef);


        SetCanvas(cDelta);

        // Signal jako prvni vytvori osy
        jetSig->Draw("P");

        // Shifted reference
        jetRefScaled->Draw("P SAME");

        // Delta recoil
        deltaRecoil->Draw("P SAME");



        TLine* lineZero = new TLine(
            jetSig->GetXaxis()->GetXmin(),
            0.0,
            jetSig->GetXaxis()->GetXmax(),
            0.0
        );

        lineZero->SetLineStyle(2);
        lineZero->SetLineColor(kGray + 2);
        lineZero->Draw("SAME");



        TLegend* legDelta = new TLegend(
            0.52,
            0.68,
            0.90,
            0.90
        );

        legDelta->SetTextSize(0.035);
        legDelta->SetFillStyle(0);
        legDelta->SetBorderSize(0);


        legDelta->AddEntry(
            (TObject*)0,
            Form(
                "OO #sqrt{s_{NN}} = 5.36 TeV %d-%d %%",
                cent[i].c1,
                cent[i].c2
            ),
            ""
        );


        legDelta->AddEntry(
            jetSig,
            "TT [10,18]",
            "lep"
        );


        legDelta->AddEntry(
            jetRefShifted,
            "TT [5,7] shifted",
            "lep"
        );


        legDelta->AddEntry(
            deltaRecoil,
            "#Delta_{recoil}",
            "lep"
        );


        legDelta->AddEntry(
            (TObject*)0,
            Form(
                "c_{ref} = %.3f #pm %.3f",
                cRef,
                cRefError
            ),
            ""
        );


        legDelta->Draw();





        

        
        



    }



    file->Close();
}







