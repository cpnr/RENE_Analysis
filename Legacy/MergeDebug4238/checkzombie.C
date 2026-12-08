void checkzombie(){
  const char* files[3] = {
    RAW_DIR "004238/FADC_004238.root.00213",
    RAW_DIR "004238/FADC_004238.root.00214",
    RAW_DIR "004238/FADC_004238.root.00215"};
  for(int i=0;i<3;i++){
    TFile* f = TFile::Open(files[i]);
    if(!f || f->IsZombie()){ printf("%s -> ZOMBIE / open FAIL\n", files[i]); }
    else{
      printf("%s -> OK  (keys=%d, size=%lld, recovered=%d)\n",
             files[i], f->GetNkeys(), f->GetSize(), f->TestBit(TFile::kRecovered));
      f->Close();
    }
  }
}
