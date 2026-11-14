//-----------------------------------------------------------------------
// header.cpp: Member functions for the Header class.
//-----------------------------------------------------------------------

/*-----------------------------------------------------------------------
 This program is free software; you can redistribute it and/or modify it
 under the terms of the GNU General Public License as published by the
 Free Software Foundation; either version 2 of the License, or (at your
 option) any later version.

 BBarolo is distributed in the hope that it will be useful, but WITHOUT
 ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
 FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
 for more details.

 You should have received a copy of the GNU General Public License
 along with BBarolo; if not, write to the Free Software Foundation,
 Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307, USA

 Correspondence concerning BBarolo may be directed to:
    Internet email: enrico.diteodoro@gmail.com
-----------------------------------------------------------------------*/

#include <memory>
#include <iostream>
#include <iomanip>
#include <cstring>
#include <sstream>
#include <cmath>
#include <cctype>
#include <vector>
#include <algorithm>
#include <fitsio.h>
#include <wcslib/wcs.h>
#include <wcslib/wcsunits.h>
#include <wcslib/wcshdr.h>
#include <wcslib/wcsfix.h>
#include <Arrays/header.hh>
#include <Utilities/utils.hh>

Header::Header () {
    
    bitpix = FLOAT_IMG;
    numAxes = bmaj = bmin = bpa = beamArea = freq0 = 0.;
    wave0 = -1;
    datamin = datamax = redshift = crota = 0.;
    dunit3 = radesys = specsys = reference = "";
    object = "NONE";
    veldef = "auto";
    pointAllocated = false;
    warning = true;
    wcs = nullptr;
    nwcs = 0;
    allocWCS();
    wcsIsGood=false;
    specConv=1;
}


Header::~Header () {
    
    if (pointAllocated) {
        delete [] dimAxes;
        delete [] crpix;
        delete [] crval;
        delete [] cdelt;
        delete [] ctype;
        delete [] cunit;
    }
    
    keys.clear();
    freeWCS();
}


void Header::allocWCS() {
    // wcslib releases wcsprm arrays with free(): always allocate with calloc.
    wcs = static_cast<struct wcsprm*>(calloc(1, sizeof(struct wcsprm)));
    wcs->flag = -1;
    nwcs = 1;
}


void Header::freeWCS() {
    if (wcs) {
        int n = nwcs > 0 ? nwcs : 1;
        wcsvfree(&n, &wcs);
    }
    wcs = nullptr;
    nwcs = 0;
}


void Header::setCrota(double val) {
    crota = val;
}


bool Header::saveWCSStruct(const struct wcsprm *wcsin) {
    // Replace this header's WCS with a deep copy of wcsin.
    if (!wcsin) return false;
    freeWCS();
    allocWCS();
    int status = wcssub(1, wcsin, 0x0, 0x0, wcs);
    if (!status) status = wcsset(wcs);
    if (status) {
        std::cerr << "BBarolo WARNING: unable to copy the WCS structure (wcslib status "
                  << status << ").\n";
        wcsIsGood = false;
        return false;
    }
    wcsIsGood = (wcs->lng!=-1) && (wcs->lat!=-1);

    // Spectral type from CTYPE3 and CUNIT3 (set before), as when the header is
    // read from a FITS file: the header of an application is filled with setters.
    if (numAxes>2) {
        std::string ct2 = makelower(ctype[2]), cu2 = makelower(cunit[2]);
        size_t f = std::string::npos;
        if (ct2.find("wav")!=f  || cu2.find("um")!=f || cu2.find("nm")!=f ||
            cu2.find("ang")!=f  || cu2.find("micr")!=f) sptype="wave";
        else if (ct2.find("freq")!=f || cu2.find("hz")!=f) sptype="freq";
        else if (ct2.find("vopt")!=f || ct2.find("felo")!=f) sptype="velo-opt";
        else if (ct2.find("vel")!=f  || ct2.find("vrad")!=f || cu2.find("m/s")!=f) sptype="velo-radio";
        else sptype="unknown";
    }
    return true;
}


Header::Header(const Header& h) {
    
    pointAllocated = false;
    wcs = nullptr;
    nwcs = 0;
    operator=(h);
}


Header& Header::operator=(const Header& h) {
    
    if(this == &h) return *this;
    
    this->numAxes = h.numAxes;
    this->bitpix  = h.bitpix;

    if (pointAllocated) {
        delete [] this->dimAxes;
        delete [] this->crpix;
        delete [] this->crval;
        delete [] this->cdelt;
        delete [] this->ctype;
        delete [] this->cunit;
    }
    
    this->pointAllocated = h.pointAllocated;
    if(this->pointAllocated) {
        this->dimAxes = new long[numAxes];
        this->crpix = new double[numAxes];
        this->crval = new double[numAxes];
        this->cdelt = new double[numAxes];
        this->cunit = new std::string[numAxes];
        this->ctype = new std::string[numAxes];
        for (int i=0; i<numAxes; i++) {
            this->dimAxes[i] = h.dimAxes[i];
            this->crpix[i] = h.crpix[i];
            this->crval[i] = h.crval[i];
            this->cdelt[i] = h.cdelt[i];
            this->ctype[i] = h.ctype[i];
            this->cunit[i] = h.cunit[i];
        }
    }   

    this->bmaj      = h.bmaj;
    this->bmin      = h.bmin;
    this->bpa       = h.bpa;
    this->bzero     = h.bzero;
    this->bscale    = h.bscale;
    this->blank     = h.blank;
    this->beamArea  = h.beamArea;
    this->epoch     = h.epoch;
    this->radesys   = h.radesys;
    this->specsys   = h.specsys;
    this->freq0     = h.freq0;
    this->wave0     = h.wave0;
    this->redshift  = h.redshift;
    this->fitsname  = h.fitsname;
    this->bunit     = h.bunit;  
    this->btype     = h.btype;
    this->object    = h.object;
    this->telescope = h.telescope;
    this->veldef    = h.veldef;
    this->sptype    = h.sptype;
    this->dunit3    = h.dunit3;
    this->drval3    = h.drval3;
    this->datamin   = h.datamin;
    this->datamax   = h.datamax;
    this->warning   = h.warning;
    this->specUnits = h.specUnits;
    this->specConv  = h.specConv;
    this->reference = h.reference;
    
//    this->wcs = h.wcs;
#pragma omp critical (wcs_header)
{
    freeWCS();
    allocWCS();
    if (h.wcs && h.wcs->flag != -1) {
        wcssub(1, h.wcs, 0x0, 0x0, this->wcs);
        wcsset(this->wcs);
    }
    this->wcsIsGood = h.wcsIsGood;
}

    for (unsigned int i=0; i<h.keys.size(); i++)
        this->keys.push_back(h.keys[i]); 
            
    calcArea();
    
    return *this;
}


void Header::setNumAx (int size){

    if (pointAllocated) {
        delete [] dimAxes;
        delete [] crpix;
        delete [] crval;
        delete [] cdelt;
        delete [] cunit;
        delete [] ctype;
    }
    numAxes = size;
    dimAxes = new long[numAxes];
    crpix   = new double[numAxes];
    crval   = new double[numAxes];
    cdelt   = new double[numAxes];
    cunit   = new std::string[numAxes];
    ctype   = new std::string[numAxes];
    pointAllocated = true;

    wcsini(true, numAxes, wcs);
}


void Header::calcArea () {
    
    float AvPixScale = (fabs(cdelt[0])+fabs(cdelt[1]))/2.;
    float scalbmaj = bmaj/AvPixScale;
    float scalbmin = bmin/AvPixScale;
    beamArea =  M_PI * (scalbmaj/2.) * (scalbmin/2.) / M_LN2;

}


bool Header::header_read (std::string fname) {

    fitsfile *fptr;
    int status=0, nfound;
    char comment[100] = {}, dumstr[50] = {}, Keys[100] = {};
    
    fitsname = fname;
 
    if (fits_open_file(&fptr, fitsname.c_str(), READONLY, &status)) {
        fits_report_error(stderr, status);
        return false;
    }
    
    status=0;
    if (fits_get_img_type(fptr, &bitpix, &status)) {
        fits_report_error(stderr, status);
        bitpix = FLOAT_IMG;
    }
        
    status=0;
    if (fits_get_img_dim(fptr, &numAxes, &status))
        fits_report_error(stderr, status);

    if (!pointAllocated) {
        dimAxes = new long [numAxes];
        crpix = new double [numAxes];
        crval = new double [numAxes];
        cdelt = new double [numAxes];
        ctype = new std::string[numAxes];
        cunit = new std::string[numAxes];
    }
    pointAllocated=true;
    
    status = 0;
    if(fits_get_img_size(fptr, numAxes, dimAxes, &status)){
      fits_report_error(stderr, status);
    }

    int nkeys;
    fits_get_hdrspace(fptr, &nkeys, NULL, &status);
    for (int i=1; i<=nkeys; i++) {
        fits_read_record(fptr,i,Keys,&status);
        keys.push_back(Keys);
    }
    
    status=0;
    fits_read_keys_dbl (fptr, "CDELT", 1, numAxes, cdelt, &nfound, &status);
    if (nfound==0) {
        Warning("HEADER WARNING: CDELTs keywords not found.");
        for (int i=0; i<numAxes; i++) {
            std::string keyw = "CD"+std::to_string(i+1)+"_"+std::to_string(i+1);
            if (fits_read_key_dbl (fptr, keyw.c_str(), &cdelt[i], comment, &status)) {
                fits_report_error(stderr, status);
                Warning("HEADER ERROR: No pixel spacing keywords found.");
                return false;
            }
        }
        Warning("HEADER WARNING: Found CDn_n keywords instead!");
    }
    
    status=0;
    fits_read_keys_dbl (fptr, "CRPIX", 1, numAxes, crpix, &nfound, &status);
    if (nfound==0) {
        Warning("HEADER ERROR: CRPIXs keywords not found.");
        return false;
    }
        
    status=0;
    fits_read_keys_dbl (fptr, "CRVAL", 1, numAxes, crval, &nfound, &status);
    if (nfound==0) {
        Warning("HEADER ERROR: CRVALSs keywords not found.");
        return false;
    }
        
    status=0;
    if (fits_read_key_dbl (fptr, "DRVAL3", &drval3, comment, &status)) {
        if (status!=202) fits_report_error(stderr, status);
        drval3=0;
    }

    char **Ctype = new char*[numAxes];
    char **Cunit = new char*[numAxes];
    for (int i=0; i<numAxes; i++) {
        Ctype[i] = new char[20];
        Cunit[i] = new char[20];
        for (int j=0; j<20; j++) Ctype[i][j]=Cunit[i][j]='\0';
    }

    status=0;
    fits_read_keys_str (fptr, "CTYPE", 1, numAxes, Ctype, &nfound, &status);
    if (nfound==0) {
        Warning("HEADER WARNING: CTYPEs keywords not found. Assuming [RA,DEC,VRAD].");
        if (numAxes>0) ctype[0] = "RA---NCP";
        if (numAxes>1) ctype[1] = "DEC--NCP";
        if (numAxes>2) ctype[2] = "VRAD";
    }
    else {
        for (int i=0; i<numAxes; i++) {
            ctype[i] = Ctype[i];
        }
    }

    if (ctype[0].find("RA")!=std::string::npos && crval[0]<0) crval[0]+=360.;

    status=0;
    fits_read_keys_str (fptr, "CUNIT", 1, numAxes, Cunit, &nfound, &status);
    if (nfound==0) {
        if (numAxes>0) cunit[0] = "deg";
        if (numAxes>1) cunit[1] = "deg";
        if (numAxes>2)
            cunit[2] = makelower(ctype[2]).find("freq")!=std::string::npos ? "hz" : "m/s";
        Warning("HEADER WARNING: CUNITs keywords not found. Assuming [deg,deg,"+cunit[2]+"]");
    }
    else {
        for (int i=0; i<numAxes; i++) {
            cunit[i] = Cunit[i];
            // Fixing "s-1" problem in CUNIT3
            if (cunit[i].find("km s-1")!=std::string::npos) cunit[i] = "km/s";
            if (cunit[i].find("m s-1")!=std::string::npos) cunit[i] = "m/s";
            if (cunit[i].empty()) {
                cunit[i] = "deg";
                if (i==2) cunit[i] = "km/s";
                if (i==3) cunit[i] = "stokes";
                std::stringstream toprint;
                toprint << "HEADER WARNING: CUNIT" << i+1 << " keywords not found. Assuming " << cunit[i] << "."; 
                Warning(toprint.str());
            }
        }
    }

    for (int i=0; i<numAxes; i++) {
        delete [] Ctype[i];
        delete [] Cunit[i];
    }
    delete [] Cunit;
    delete [] Ctype;
        
    status=0;
    if (fits_read_key_str (fptr, "DUNIT3", dumstr, comment, &status)) {
        if (status!=202) fits_report_error(stderr, status);
        dunit3 = "NONE";
    }
    else dunit3 = dumstr;

    status=0;
    if (fits_read_key_str (fptr, "BUNIT", dumstr, comment, &status)) {
        if (status==202)
            Warning("HEADER WARNING: BUNIT keyword not found.");
        else fits_report_error(stderr, status);
        bunit = "NONE";
    }
    else bunit = dumstr;

    if (makelower(bunit).find("beam-1")!=std::string::npos &&
        makelower(bunit).find("jy")!=std::string::npos)
            bunit = "JY/BEAM";
    
    status=0;
    if (fits_read_key_str (fptr, "BTYPE", dumstr, comment, &status)) {
        btype = "NONE";
    }
    else btype = dumstr;
    
    status=0;
    if (fits_read_key_flt (fptr, "BZERO", &bzero, comment, &status)) {
        bzero = 0;
    }

    status=0;
    if (fits_read_key_flt (fptr, "BSCALE", &bscale, comment, &status)) {
        bscale = 1;
    }
    
    status=0;
    if (fits_read_key_flt (fptr, "BLANK", &blank, comment, &status)) {
        blank = 0;
    }
    
    status=0;
    if (fits_read_key_flt (fptr, "EPOCH", &epoch, comment, &status)) {
        status=0;
        if (fits_read_key_flt (fptr, "EQUINOX", &epoch, comment, &status))
            epoch = 0;
    }
    
    status=0;
    if (fits_read_key_str (fptr, "RADECSYS", dumstr, comment, &status)) {
        status=0;
        if (fits_read_key_str (fptr, "RADESYS", dumstr, comment, &status)) {
            if (epoch>1984) radesys = "FK5";
            else if (epoch!=0) radesys = "FK4";
            else radesys = "ICRS";
        }
        else radesys = dumstr;
    }
    else radesys = dumstr;
    
    status=0;
    if (fits_read_key_dbl (fptr, "CROTA", &crota, comment, &status)) {
        crota = 0;
    }
    
    status=0;
    if (fits_read_key_dbl (fptr, "DATAMIN", &datamin, comment, &status)) {
        datamin = 0;
    }

    status=0;
    if (fits_read_key_dbl (fptr, "DATAMAX", &datamax, comment, &status)) {
        datamax = 0;
    }
    
    
    // Special keywords for spectral axis
    // Spectral axis is assumed to be last axis if numAxes<=3 or 3rd axis if numAxes>3
    std::string cu2 = makelower(cunit[numAxes-1]);
    std::string ct2 = makelower(ctype[numAxes-1]);
    size_t f = std::string::npos;
    if (numAxes>3) {
        cu2 = makelower(cunit[2]);
        ct2 = makelower(ctype[2]);
    }
        
    status=0;
    specsys = "";
    if (fits_read_key_str (fptr, "SPECSYS", dumstr, comment, &status)) {
        // Looking for AIPS VELREF keyword
        status=0;
        float velref = 0;
        if (fits_read_key_flt (fptr, "VELREF", &velref, comment, &status)) {
            // Check if CTYPE3 has some information
            if      (ct2.find("lsr")!=f) specsys = "LSRK";
            else if (ct2.find("hel")!=f) specsys = "BARYCENT";
            else if (ct2.find("top")!=f) specsys = "TOPOCENT";
        }
        else {
            if      (velref==1 || velref==257) specsys = "LSRK";
            else if (velref==2 || velref==258) specsys = "BARYCENT";
            else if (velref==3 || velref==259) specsys = "TOPOCENT";
            specsys = "";
        }
    }
    else specsys = dumstr;
    
    if (fits_read_key_str (fptr, "REFERENC", dumstr, comment, &status)) 
        reference = "";
    else reference = dumstr;
    
    // Setting spectral type axis
    if (ct2.find("wav")!=f  || cu2.find("um")!=f || cu2.find("nm")!=f ||
        cu2.find("ang")!=f  || cu2.find("micr")!=f) sptype="wave";
    else if (ct2.find("freq")!=f || cu2.find("hz")!=f) sptype="freq";
    else if (ct2.find("vopt")!=f || ct2.find("felo")!=f) sptype="velo-opt";
    else if (ct2.find("vel")!=f  || ct2.find("vrad")!=f || cu2.find("m/s")!=f) sptype="velo-radio";
    else sptype="unknown";
        
    status=0;
    if (fits_read_key_dbl (fptr, "FREQ0", &freq0, comment, &status)) {
        status=0;
        if (fits_read_key_dbl (fptr, "RESTFREQ", &freq0, comment, &status)) {
            status=0;
            if (fits_read_key_dbl (fptr, "RESTFRQ", &freq0, comment, &status)) {
                
                if (dunit3=="NONE" || drval3==0 || (cu2.find("hz")!=f && cu2.find("m/s")!=f)) {
                    Warning("HEADER WARNING: FREQ0-RESTFREQ keyword not found. Assuming 1.4204057 GHz.");
                    freq0 = 0.1420405751786E10;
                }
                else {
                    double drval3ms=0., crval3hz=0.;
                    if (makelower(dunit3)=="km/s") drval3ms=drval3*1000;
                    else if (makelower(dunit3)=="m/s") drval3ms=drval3;
                    if (cu2=="hz") crval3hz = crval[2];
                    else if (cu2=="mhz") crval3hz=crval[2]*1.E06;
                    else if (cu2=="ghz") crval3hz=crval[2]*1.E09;
                    freq0 = crval3hz*sqrt((299792458.+drval3ms)/(299792458.-drval3ms));
                }
            }
        }
    }
    
    status=0;
    if (fits_read_key_str (fptr, "OBJECT", dumstr, comment, &status)) {
        if (status==202) Warning("HEADER WARNING: OBJECT keyword not found.");
        else fits_report_error(stderr, status);
        object = "NONE";
    }
    else object = dumstr;

    for (auto i=0; i<object.size();i++) {
        if (object[i]=='/' || object[i]=='\\') object.replace(i,1, "-");
        if (object[i]=='(' || object[i]==')')  object.replace(i,1, "-");
        if (isspace(object[i])) object.replace(i,1, "_");
    }    

    status = 0;
    if (fits_read_key_str (fptr, "TELESCOP", dumstr, comment, &status)) {
        status = 0;
        if (fits_read_key_str (fptr, "INSTRUME", dumstr, comment, &status)) {
            if (status==202) Warning("HEADER WARNING: TELESCOP-INSTRUME keywords not found.");
            else fits_report_error(stderr, status);
            telescope = "NONE";
        }
        else telescope = dumstr;
    }
    else telescope = dumstr;
    
    double clbmaj=0, clbmin=0;
    status=0;
    if (fits_read_key_dbl (fptr, "BMAJ", &bmaj, comment, &status)) {
        status = 0;
        if (fits_read_key_dbl (fptr, "BMMAJ", &bmaj, comment, &status)) {
            status = 0;
            if (fits_read_key_dbl (fptr, "CLBMMAJ", &clbmaj, comment, &status)) {
                if (status==202) Warning("HEADER WARNING: BMAJ-BMMAJ-CLBMMAJ keywords not found.");
                else fits_report_error(stderr, status);
                bmaj = 0;
            }
        }
    }
    
    status=0;
    if (fits_read_key_dbl (fptr, "BMIN", &bmin, comment, &status)) {
        status = 0;
        if (fits_read_key_dbl (fptr, "BMMIN", &bmin, comment, &status)) {
            status = 0;
            if (fits_read_key_dbl (fptr, "CLBMMIN", &clbmin, comment, &status)) {
                if (status==202) Warning("HEADER WARNING: BMIN-BMMIN-CLBMMIN keywords not found.");
                else fits_report_error(stderr, status);
                bmin = 0;
            }
        }
    }
    
    status=0;
    if (fits_read_key_dbl (fptr, "BPA", &bpa, comment, &status)) {
        status = 0;
        if (fits_read_key_dbl (fptr, "BMPA", &bpa, comment, &status)) {
            if (status==202) Warning("HEADER WARNING: BPA-BMPA keywords not found.");
            else fits_report_error(stderr, status);
            bpa = 0;
        }
    }
    
    if (bmaj==0 && bmin==0 && bpa==0 && clbmaj==0 && clbmin==0) {
        for (unsigned int i=0; i<keys.size(); i++) {
            int found = keys[i].find("BMAJ=");
            char *pEnd;
            if (found>=0) {
                pEnd = &keys[i].at(found+5);
                bmaj = strtod(pEnd,NULL);
            }
            found = keys[i].find("BMIN=");
            if (found>=0) {
                pEnd = &keys[i].at(found+5);
                bmin = strtod(pEnd,NULL);

            }
            found = keys[i].find("BPA=");
            if (found>=0) {
                pEnd = &keys[i].at(found+4);
                bpa = strtod(pEnd,NULL);
            }
        }
        if (bmaj!=0 && bmin!=0 && warning) {
            std::cout << std::setprecision(5);
            std::cout << "\n--------> WARNING: beam information found in HISTORY keywords: <--------\n"
                      << " BMAJ = " << bmaj << " " << cunit[0]
                      << "  BMIN = " << bmin << " " << cunit[0]
                      << "  BPA = "  << bpa  << " DEGREE\n";
            std::cout << " It is heartily recommended to check these values before going on!!\n\n";
        }
    }    
    
    char bm[30];
    status=0;
    fits_read_key_str (fptr, "BMMAJ", bm, comment, &status);
    std::string bmstr = bm;
    bool arcsecbeam = false;
    int found = bmstr.find("D");
    if (found>=0) arcsecbeam = true;
    if (arcsecbeam) bmaj /= 3600.;
    
    status=0;
    fits_read_key_str (fptr, "BMMIN", bm, comment, &status);
    bmstr = bm;
    arcsecbeam = false;
    found = bmstr.find("D");
    if (found>=0) arcsecbeam = true;
    if (arcsecbeam) bmin /= 3600.;
    
    if (clbmaj!=0) bmaj = clbmaj/3600.;
    if (clbmin!=0) bmin = clbmin/3600.;

    
    // Reading in WCS
    int noComments = 1;     // fits_hdr2str will ignore COMMENT, HISTORY etc
    int nExc = 0;
    char *hdr=0;

    // Read in the entire PHU of the FITS file to a std::string.
    // This will be read by the wcslib functions to extract the WCS.
    status = 0;
    fits_hdr2str(fptr, noComments, NULL, nExc, &hdr, &nkeys, &status);

    freeWCS();

    int relax=1; // for wcspih -- admit all recognised informal WCS extensions
    int ctrl=2;  // for wcspih -- report each rejected card and its reason for rejection
    int nreject;
    // Parse the FITS header to fill in the wcsprm structure
    status=wcspih(hdr, nkeys, relax, ctrl, &nreject, &nwcs, &wcs);
    fits_free_memory(hdr, &status);
    status = 0;

    // Only the primary WCS (wcs[0]) is used. All nwcs structs are freed in freeWCS().
    if (nwcs < 1 || !wcs) {
        freeWCS();
        allocWCS();
        wcsini(true, numAxes, wcs);
    }

    int stat[NWCSFIX];
    // Applies all necessary corrections to the wcsprm structure
    //  (missing cards, non-standard units or spectral types, ...)
    status = wcsfix(1, (const int*)dimAxes, wcs, stat);

    // Set up the wcsprm struct. Report if something goes wrong.
    status = wcsset(wcs);
    // Re-do the corrections to account for things like NCP projections
    status = wcsfix(1, (const int*)dimAxes, wcs, stat);

    char stype[5],scode[5],sname[22],units[8],ptype,xtype;
    int restreq;
    status = spctyp(wcs->ctype[wcs->spec],stype,scode,sname,units,&ptype,&xtype,&restreq);
    
    specUnits = makelower(wcs->cunit[wcs->spec]);
    
    if((wcs->lng!=-1) && (wcs->lat!=-1)) wcsIsGood = true;
    
    // Setting up conversion factor between header units and the spectral units that wcsp2s outputs:
    // -> Hz for freq axis, -> m for wavelenght axis and m/s for velocity axis. 
    if (cu2=="km/s") specConv = 1/1000.;
    if (cu2=="mhz")  specConv = 1/1E06;
    if (cu2=="ghz")  specConv = 1/1E09;
    if (cu2=="micron" || cu2=="mum" || cu2=="um")  specConv = 1E06;
    if (cu2=="a" || cu2=="ang" || cu2=="angstrom") specConv = 1E10;

    // Close the FITS File
    status=0;
    if (fits_close_file(fptr, &status))
        fits_report_error(stderr, status);
    
    calcArea();

    return true;
}


void Header::headwrite (fitsfile *fptr, short numDim, bool fullHead) {
    
    int status=0;
    char com[]= "  ";
    
    fits_update_key_dbl(fptr, "CRPIX1", crpix[0], 10, com, &status);
    fits_update_key_dbl(fptr, "CRVAL1", crval[0], 10, com, &status);
    fits_update_key_dbl(fptr, "CDELT1", cdelt[0], 10, com, &status);
    fits_update_key_str(fptr, "CTYPE1", ctype[0].c_str(), com, &status);
    fits_update_key_str(fptr, "CUNIT1", cunit[0].c_str(), com, &status);
    
    if (numDim>1) {
        fits_update_key_dbl(fptr, "CRPIX2", crpix[1], 10, com, &status);
        fits_update_key_dbl(fptr, "CRVAL2", crval[1], 10, com, &status);
        fits_update_key_dbl(fptr, "CDELT2", cdelt[1], 10, com, &status);
        fits_update_key_str(fptr, "CTYPE2", ctype[1].c_str(), com, &status);
        fits_update_key_str(fptr, "CUNIT2", cunit[1].c_str(), com, &status);    
    }
    
    if (numDim>2) {
        fits_update_key_dbl(fptr, "CRPIX3", crpix[2], 10, com, &status);
        fits_update_key_dbl(fptr, "CRVAL3", crval[2], 10, com, &status);
        fits_update_key_dbl(fptr, "CDELT3", cdelt[2], 10, com, &status);
        fits_update_key_str(fptr, "CTYPE3", ctype[2].c_str(), com, &status);
        fits_update_key_str(fptr, "CUNIT3", cunit[2].c_str(), com, &status);
        //if (drval3!=0) fits_update_key_dbl(fptr, "DRVAL3", drval3, 10, com, &status);
        //if (dunit3!="NONE") fits_update_key_str(fptr, "DUNIT3", dunit3.c_str(), com, &status);
    }

    fits_update_key_str(fptr, "BUNIT", bunit.c_str(), com, &status);
    if (btype!="NONE") fits_update_key_str(fptr, "BTYPE", btype.c_str(), com, &status);
    
    if (bmaj!=0) fits_update_key_dbl(fptr, "BMAJ", bmaj, 10, com, &status);
    if (bmin!=0) fits_update_key_dbl(fptr, "BMIN", bmin, 10, com, &status);
    fits_update_key_dbl(fptr, "BPA", bpa, 10, com, &status);
    
    if (object!="NONE") fits_update_key_str(fptr, "OBJECT", object.c_str(), com, &status);
    if (epoch!=0) fits_update_key_flt(fptr, "EQUINOX", epoch, 10, com, &status);
    fits_update_key_str(fptr, "RADESYS", radesys.c_str(), com, &status);
    if (specsys!="") fits_update_key_str(fptr, "SPECSYS", specsys.c_str(), com, &status);
    
    if (telescope!="NONE") fits_update_key_str(fptr, "TELESCOP", telescope.c_str(), com, &status);
    if (freq0!=0) fits_update_key_dbl(fptr, "RESTFRQ", freq0, 10, com, &status);
    if (datamax!=0) fits_update_key_dbl(fptr, "DATAMAX", datamax, 10, com, &status);
    if (datamin!=0) fits_update_key_dbl(fptr, "DATAMIN", datamin, 10, com, &status);
    
    if (reference!="") fits_update_key_str(fptr, "REFERENC", reference.c_str(), com, &status);
    //fits_update_key_flt(fptr, "BZERO", bzero, 12, com, &status);
    //fits_update_key_flt(fptr, "BSCALE", bscale, 12, com, &status);
    //fits_update_key_flt(fptr, "BLANK", blank, 12, com, &status);
    
    if (fullHead) {
        for (auto i=0; i<keys.size(); i++) {
            status=0;
            bool towrite = false;
            int hist = keys[i].find("HISTORY");
            
            if(hist>=0) towrite=true;
            else {
                int found = keys[i].find("="); 
                if (found>=0) {
                    char keyname [] = "                                                                                  ";
                    strncpy(keyname, keys[i].c_str(),found);
                    char card[100];
                    if (fits_read_card(fptr, keyname, card, &status)) towrite=true;
                }
            }
            if (towrite) {
                status=0;
                fits_write_record(fptr, keys[i].c_str(), &status);
            }
        }
        
    }
    
    fits_report_error(stderr, status); 
    
}


void Header::updateWCS() {

    // Define the wcsprm structure given the entries in the Header

    //wcsvfree(&nwcs,&wcs);
    //wcsini(true,numAxes,wcs);
    //wcs->flag = 0;
    for (short i=0; i<numAxes; i++) {
        wcs->crpix[i] = crpix[i];
        wcs->crval[i] = crval[i];
        wcs->cdelt[i] = cdelt[i];
        strcpy(&wcs->cunit[i][0],cunit[i].c_str());
        strcpy(&wcs->ctype[i][0],ctype[i].c_str());
    }

    int stat[NWCSFIX];
    int status = wcsfix(1, (const int*)dimAxes, wcs, stat);
    status = wcsset(wcs);
    status = wcsfix(1, (const int*)dimAxes, wcs, stat);

    if((wcs->lng!=-1) && (wcs->lat!=-1)) wcsIsGood = true;

}


std::string Header::lngtype() {
    std::string lngtyp(wcs->lngtyp);
    if(removeLeadingBlanks(lngtyp)==""){
        lngtyp = wcs->ctype[wcs->lng];
        return lngtyp.substr(0,4);
  }
  else return lngtyp;
}


std::string Header::lattype() {
    std::string lattyp(wcs->lattyp);
    if(removeLeadingBlanks(lattyp)==""){
        lattyp = wcs->ctype[wcs->lat];
        return lattyp.substr(0,4);
    }
    else return lattyp;
}


int Header::wcsToPix(const double *world, double *pix, size_t npts) {

    ///  @details
    ///   Uses wcs to convert the three-dimensional world coordinate position
    ///   referenced by world to pixel coordinates, which are placed in the
    ///   array pix[].
    ///   world is assumed to hold the positions of npts points.
    ///   Offsets the pixel values by 1 to account for the C arrays being
    ///   indexed to 0.
    ///
    /// \param wcs The wcsprm struct containing the WCS information.
    /// \param world The array of world coordinates.
    /// \param pix The returned array of pixel coordinates.
    /// \param npts The number of distinct pixels in the arrays.

    int naxis=wcs->naxis,status=0;
    int specAxis = wcs->spec;
    if(specAxis<0) specAxis=2;
    if(specAxis>=naxis) specAxis = naxis-1;

    // Test to see if there are other axes present, eg. stokes
    if(wcs->naxis>naxis) naxis = wcs->naxis;

    // Add entries for any other axes that are present, keeping the
    //   order of pixel positions the same
    double *tempworld = new double[naxis*npts];
    for(size_t pt=0;pt<npts;pt++){
        for(int axis=0;axis<naxis;axis++)
            tempworld[pt*naxis+axis] = wcs->crval[axis];
        tempworld[pt*naxis + wcs->lng] = world[pt*3+0];
        tempworld[pt*naxis + wcs->lat] = world[pt*3+1];
        tempworld[pt*naxis + specAxis] = world[pt*3+2];
    }

    int    *stat   = new int[npts];
    double *temppix = new double[naxis*npts];
    double *imgcrd = new double[naxis*npts];
    double *phi    = new double[npts];
    double *theta  = new double[npts];
    status=wcss2p(wcs,npts,naxis,tempworld,phi,theta,imgcrd,temppix,stat);
    
    // I often get an error but it seems that the conversion is doing fine. Workaround here. 
    if (status==9 && stat[0]==3) status=0;
    if(status>0){
        std::cerr << "\nCannot convert to wcs. WCS error code = " << status
                  << ": stat="<<stat[0] << " : " << wcsStatusMessage(status) << std::endl;
    }
    else{
        // correct from 1-indexed to 0-indexed pixel array
        //  and return just the spatial/velocity information,
        //  keeping the order of the pixel positions the same.
        for(size_t pt=0; pt<npts; pt++){
            pix[pt*naxis + 0] = temppix[pt*naxis + wcs->lng] - 1.;
            pix[pt*naxis + 1] = temppix[pt*naxis + wcs->lat] - 1.;
            pix[pt*naxis + 2] = temppix[pt*naxis + specAxis] - 1.;
        }
    }

    delete [] stat;
    delete [] imgcrd;
    delete [] temppix;
    delete [] phi;
    delete [] theta;
    delete [] tempworld;
    return status;
}


int Header::pixToWCS(const double *pix, double *world, size_t npts) {

    ///   Uses wcs to convert the three-dimensional pixel positions referenced
    ///   by pix to world coordinates, which are placed in the array world[].
    ///   pix is assumed to hold the positions of npts points.
    ///   Offsets these pixel values by 1 to account for the C arrays being
    ///   indexed to 0.
    ///
    ///   \param pix The array of pixel coordinates.
    ///   \param world The returned array of world coordinates.
    ///   \param npts The number of distinct pixels in the arrays.

    int naxis=wcs->naxis,status=0;
    int specAxis = wcs->spec;
    if(specAxis<0) specAxis=2;
    if(specAxis>=naxis) specAxis = naxis-1;

    // correct from 0-indexed to 1-indexed pixel array
    // Add entries for any other axes that are present,
    // keeping the order of pixel positions the same

    double *newpix = new double[naxis*npts];
    for(size_t pt=0;pt<npts;pt++){
      for(int i=0;i<naxis;i++) newpix[pt*naxis+i] = 1.;
      newpix[pt*naxis+wcs->lng] += pix[pt*3+0];
      newpix[pt*naxis+wcs->lat] += pix[pt*3+1];
      newpix[pt*naxis+specAxis] += pix[pt*3+2];
    }

    int    *stat      = new int[npts];
    double *imgcrd    = new double[naxis*npts];
    double *tempworld = new double[naxis*npts];
    double *phi       = new double[npts];
    double *theta     = new double[npts];
    status=wcsp2s(wcs, npts, naxis, newpix, imgcrd, phi, theta, tempworld, stat);

    if(status>0){
        std::cerr << "\nCannot convert to wcs. WCS error code = " << status
                  << ": stat="<<stat[0] << " : " << wcsStatusMessage(status) << std::endl;
    }
    else {
        // return just the spatial/velocity information, keeping the
        // order of the pixel positions the same.
        for(size_t pt=0; pt<npts; pt++){
            world[pt*3+0] = tempworld[pt*naxis + wcs->lng];
            world[pt*3+1] = tempworld[pt*naxis + wcs->lat];
            world[pt*3+2] = tempworld[pt*naxis + specAxis];
        }
    }

    delete [] stat;
    delete [] imgcrd;
    delete [] tempworld;
    delete [] phi;
    delete [] theta;
    delete [] newpix;
    return status;

}


double Header::getZphys(double z, bool convert) {
    
    // This function converts from a channel value (0-indexed) to a spectral value
    // in physical units (same units as the spectral axis). If convert=false, return the units of WCSLIB.
    // If bad WCS or if errors in WCS retrieving, no error is thrown, just return input value
    
    std::unique_ptr<double[]> pix_buf = std::make_unique<double[]>(numAxes); double *pix = pix_buf.get(); std::unique_ptr<double[]> world_buf = std::make_unique<double[]>(numAxes); double *world = world_buf.get();
    for (int i=0; i<numAxes; i++) pix[i]=world[i]=0;
    pix[wcs->spec] = z;
    
    double retvalue;
    if (!pixToWCS(pix,world,1)) {
        retvalue = world[wcs->spec];
        if (convert) retvalue*=specConv;
    }
    else retvalue = (z+1-crpix[wcs->spec])*cdelt[wcs->spec]+crval[wcs->spec];

    return retvalue;
}


double Header::getZgrid(double specvalue, bool convert) {
    
    // This function converts from a spectral value in physical units (same units as the spectral axis). 
    // to channel value (0-indexed). If convert=false, return the units of WCSLIB.
    // If bad WCS or if errors in WCS retrieving, no error is thrown, just return input value
    
    std::unique_ptr<double[]> pix_buf = std::make_unique<double[]>(numAxes); double *pix = pix_buf.get(); std::unique_ptr<double[]> world_buf = std::make_unique<double[]>(numAxes); double *world = world_buf.get();
    for (int i=0; i<numAxes; i++) pix[i]=world[i]=0;
    
    world[wcs->spec] = specvalue;
    if (convert) world[wcs->spec]/=specConv;
    if (!wcsToPix(world,pix,1)) return pix[wcs->spec];
    else return (specvalue-crval[wcs->spec])/cdelt[wcs->spec]+crpix[wcs->spec]-1;
}



bool Header::checkHeader() {
    
    // Performs a few checks to verify that the header is compatible with BBarolo's needs
    
    bool allgood = true;
    
    // Checking that CDELT1 is negative
    if (cdelt[0]>0) {
        Warning("HEADER CHECK: BBAROLO expects a negative CDELT1.");
        allgood = false;
    }
    
    // Checking that the values of CDELT1-2 make sense
    double lowval = 1E-06, highval = 0.5;  // Expecting cdelts between 1E-06 and .5 degrees
    double fac = 0;
    string cunit1 = makelower(cunit[0]);
    string cunit2 = makelower(cunit[1]);
    if (cunit1.find("deg")!=std::string::npos && cunit2.find("deg")!=std::string::npos) 
        fac = 1;
    else if (cunit1.find("arcm")!=std::string::npos && cunit2.find("arcm")!=std::string::npos) 
        fac = 60;
    else if (cunit1.find("arcs")!=std::string::npos && cunit2.find("arcs")!=std::string::npos) 
        fac = 3600;
    
    if (fac>0 && (fabs(cdelt[0])<fac*lowval || fabs(cdelt[0])>fac*highval 
        || fabs(cdelt[1])<fac*lowval || fabs(cdelt[1])>fac*highval) ) {
        Warning("HEADER CHECK: CDELT1 and/or CDELT2 values are suspiciously large or small. ");
        allgood = false;
    }
    
    // Checking that the values of CRPIX3 is not far off for spectral axis with varying v_delta
    if (sptype=="velo-opt" && numAxes>2) {
        if (crpix[2]<-50 || crpix[2]>dimAxes[2]+50) {
            Warning("HEADER CHECK: CRPIX3 is very outside the channel range and CDELT3 is not constant.");
            Warning("              This may create issues when building up a kinematical model.");
            Warning("              Please update the data with a spectral reference channel inside cube.");
            Warning("              I will fix it for this run, but you should change it in your data. ");
            double v1 = getZphys(0);
            double v2 = getZphys(1);
            double dv = v2 - v1;
            Warning("              For example, change to : CRPIX3 = 1");
            Warning("                                       CRVAL3 = " + to_string(v1));
            Warning("                                       CDELT3 = " + to_string(dv));
            allgood = false;
        
            crpix[2] = 1;
            crval[2] = v1;
            cdelt[2] = dv;
            cunit[2] = "m/s";
            updateWCS();
        }
    }
    
    // Checking that BMAJ and BMIN make sense
    if (beamArea!=0) {
        if (fabs(bmaj/cdelt[0])<1  || fabs(bmin/cdelt[1])<1 ||
            fabs(bmaj/cdelt[0])>30 || fabs(bmin/cdelt[1])>30) {
            Warning("HEADER CHECK: BMAJ and/or BMIN values are suspiciously large or small. ");
            allgood = false;
        }
    }
    
    if (numAxes>2) {
        // Checking that CTYPE3 is not WAVELENGTH (e.g. CALIFA)
        string ctype3 = makelower(ctype[2]);
        if (ctype3.find("wavelength")!=std::string::npos) {
            Warning("HEADER CHECK: CYTPE3=WAVELENGTH is not FITS standard. Change it to WAVE!");
            allgood = false;
        }
    }
    return allgood;

}


template <class T>
bool Header::read_keyword(std::string keyword, T &key, bool err) {
    
    int datatype=-1;
    if (std::is_same<T, int>::value) datatype=TINT;
    else if (std::is_same<T, long>::value) datatype=TLONG;
    else if (std::is_same<T, float>::value) datatype=TFLOAT;
    else if (std::is_same<T, double>::value) datatype=TDOUBLE;
    else {
        std::cerr << "Error: unknown type of keyword "<< keyword << std::endl;
        return false;
    }

    fitsfile *fptr;
    int status=0;
    char comment[72];

    if (fits_open_file(&fptr, fitsname.c_str(), READONLY, &status)) {
        fits_report_error(stderr, status);
        return false;
    }
    status = 0;
    if (fits_read_key(fptr, datatype, keyword.c_str(), &key, comment, &status)) {
        if (err) fits_report_error(stderr, status);
        return false;
    }
    status = 0;
    if (fits_close_file(fptr, &status))
        fits_report_error(stderr, status);

    return true;
}
template bool Header::read_keyword(std::string,int&,bool);
template bool Header::read_keyword(std::string,long&,bool);
template bool Header::read_keyword(std::string,float&,bool);
template bool Header::read_keyword(std::string,double&,bool);


template <>
bool Header::read_keyword<std::string>(std::string keyword, std::string &key, bool err) {
    
    fitsfile *fptr;
    int status=0;
    char comment[72];
        
    if (fits_open_file(&fptr, fitsname.c_str(), READONLY, &status)) {
        fits_report_error(stderr, status);
        return false;
    }
    
    char *Key = new char[200];
    status = 0;
    if (fits_read_key_str (fptr, keyword.c_str(), Key, comment, &status)) {
        if (err) fits_report_error(stderr, status);
        return false;
    }
    
    key = Key;
    
    status = 0;
    if (fits_close_file(fptr, &status))
        fits_report_error(stderr, status);
    
    delete [] Key;
    return true;
}


