#include "../include/LHEWriterSD.h"

#include <cstdio>
#include <stdexcept>

// Fixed width ("%+.8e" is always 15 characters), so the placeholder can be overwritten in place.
static std::string xsecLine(double xsec, double xsecErr, double xmax)
{
  char buf[128];
  snprintf(buf, sizeof buf, "%+.8e %+.8e %+.8e 1", xsec, xsecErr, xmax);
  return std::string(buf);
}

LHEWriterSD::LHEWriterSD(const std::string& fileName, const LHEInit& in, const std::string& headerText,
                         const std::vector<std::string>& altWeightNames)
{
  oF.open(fileName.c_str());
  if (!oF) throw std::runtime_error("LHEWriterSD: cannot open " + fileName);
  oF << "<LesHouchesEvents version=\"3.0\">\n";
  oF << "<header>\n";
  // CDATA: the free text contains "<" (e.g. "|t| < 1 GeV^2"), which strict XML parsers (CMSSW LHESource) reject
  oF << "<InstantonGenSD><![CDATA[\n" << headerText << "]]></InstantonGenSD>\n";
  if (!altWeightNames.empty()) {
    oF << "<initrwgt>\n<weightgroup name=\"InstantonGenSD\" combine=\"none\">\n";
    for (size_t i = 0; i < altWeightNames.size(); i++)
      oF << "<weight id=\"" << i + 1 << "\"> " << altWeightNames[i] << " </weight>\n";
    oF << "</weightgroup>\n</initrwgt>\n";
  }
  oF << "</header>\n";
  oF << "<init>\n";
  char buf[256];
  snprintf(buf, sizeof buf, "%d %d %.10e %.10e %d %d %d %d %d 1\n", in.idA, in.idB, in.eA, in.eB,
           in.pdfgA, in.pdfgB, in.pdfsA, in.pdfsB, in.idwtup);
  oF << buf;
  xsecPos = oF.tellp();
  oF << xsecLine(0.0, 0.0, 0.0) << "\n";
  oF << "</init>\n";
}

void LHEWriterSD::writeEvent(const std::vector<particle>& parts, double xwgtup, double scalup, double aqcdup,
                             const std::vector<double>& altWeights, const std::string& comment)
{
  char buf[512];
  oF << "<event>\n";
  snprintf(buf, sizeof buf, "%d 1 %+.10e %.6e %.6e %.6e\n", int(parts.size()), xwgtup, scalup, 7.2973525e-3, aqcdup);
  oF << buf;
  for (size_t i = 0; i < parts.size(); i++) {
    const particle& p = parts[i];
    bool incoming = (i < 2);
    snprintf(buf, sizeof buf, "%d %d %d %d %d %d %+.12e %+.12e %+.12e %.12e %.6e 0 9\n", p.pid,
             incoming ? -1 : 1, incoming ? 0 : 1, incoming ? 0 : 2, p.color[0], p.color[1],
             p.p4v.Px(), p.p4v.Py(), p.p4v.Pz(), p.p4v.E(), double(p.mass));
    oF << buf;
  }
  if (!altWeights.empty()) {
    oF << "<rwgt>\n";
    for (size_t i = 0; i < altWeights.size(); i++) {
      snprintf(buf, sizeof buf, "<wgt id=\"%zu\"> %+.10e </wgt>\n", i + 1, altWeights[i]);
      oF << buf;
    }
    oF << "</rwgt>\n";
  }
  if (!comment.empty()) oF << "# " << comment << "\n";
  oF << "</event>\n";
}

void LHEWriterSD::close(double xsecPb, double xsecErrPb, double xmaxup)
{
  oF << "</LesHouchesEvents>\n";
  oF.seekp(xsecPos);
  oF << xsecLine(xsecPb, xsecErrPb, xmaxup);  // same length as the placeholder
  oF.close();
}
