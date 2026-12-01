#include <TFile.h>
#include <TInterpreter.h>
#include <TROOT.h>
#include <TString.h>
#include <TTree.h>
#include <sys/stat.h>
#include <unistd.h>
#include <exception>
#include <iostream>
#include <memory>

// Sigma only: the archived constructor's object value is not a process status.
int sigma0_reconstruct(const char *macro, const char *stem, const char *started) {
    try {
        for (const char *value : {macro, stem, started})
            if (!value || TString(value).Contains("\"") || TString(value).Contains("\\") ||
                TString(value).Contains("\n") || TString(value).Contains("\r")) return 20;
        Int_t error = TInterpreter::kNoError;
        const auto loaded = gROOT->ProcessLine(TString::Format(".L \"%s\"", macro), &error);
        if (error != TInterpreter::kNoError || loaded < 0) return 21;
        // Keep the exact constructor, reaction, mass and archived Process().
        gROOT->ProcessLine(TString::Format(
            "recon_hcana sigma_reconstruction(\"%s\", \"kaon\", 0.493677);", stem), &error);
        if (error != TInterpreter::kNoError) return 22;
        const TString output = TString::Format("%s_recon.root", stem);
        struct stat product, marker;
        if (lstat(output.Data(), &product) || stat(started, &marker) ||
            !S_ISREG(product.st_mode) || product.st_size <= 0 || access(output.Data(), R_OK) ||
            product.st_mtim.tv_sec < marker.st_mtim.tv_sec ||
            (product.st_mtim.tv_sec == marker.st_mtim.tv_sec &&
             product.st_mtim.tv_nsec <= marker.st_mtim.tv_nsec)) return 23;
        std::unique_ptr<TFile> file(TFile::Open(output.Data(), "READ"));
        if (!file || !file->IsOpen() || file->IsZombie() || file->TestBit(TFile::kRecovered)) return 24;
        auto *tree = dynamic_cast<TTree *>(file->Get("h10"));
        if (!tree || tree->GetEntries() <= 0 || tree->GetEntry(0) <= 0) return 25;
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "Sigma reconstruction exception: " << error.what() << std::endl;
        return 26;
    } catch (...) {
        std::cerr << "Sigma reconstruction exception" << std::endl;
        return 27;
    }
}
