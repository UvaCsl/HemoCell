#include "gtest/gtest.h"

#include "config.h"
#include "error.h"
#include "porousMedium.h"

#include <cmath>
#include <limits>
#include <memory>
#include <string>

// The permeability laws of the porous medium as pure functions, against values
// computed by hand from their formulas, and their construction from XML.

namespace {

const T infinity = std::numeric_limits<T>::infinity();

// The law of a <component> element given as text; fatal errors throw.
std::unique_ptr<hemo::PermeabilityLaw> lawFrom(const std::string & xml) {
  tinyxml2::XMLDocument document;
  EXPECT_EQ(document.Parse(xml.c_str()), tinyxml2::XML_SUCCESS) << xml;
  hemo::XMLElement component(document.FirstChildElement());
  return hemo::permeabilityLawFromXML(component);
}

// The message of the fatal error that building the law from `xml` raises.
std::string errorOf(const std::string & xml) {
  hemo::FatalErrorsThrow guard;
  try {
    lawFrom(xml);
  } catch (const hemo::FatalError & e) { return e.what(); }
  return "(no error)";
}

} // namespace

TEST(PermeabilityLaw, Linear) {
  // 1/K = (phi / phiRef) / KRef: phi 0.25, phiRef 0.5, KRef 2e-15 m^2.
  hemo::LinearPermeability law(2e-15, 0.5);
  EXPECT_EQ(law.inversePermeability(0), 0.);
  EXPECT_DOUBLE_EQ(law.inversePermeability(0.25), 2.5e14);
  EXPECT_DOUBLE_EQ(law.inversePermeability(0.5), 5e14);
  EXPECT_EQ(law.name(), "linear");
}

TEST(PermeabilityLaw, KozenyCarman) {
  // 1/K = C phi^2 / (Psi^2 d^2 (1 - phi)^3): 180 * 0.09 / (4e-12 * 0.343).
  hemo::KozenyCarmanPermeability law(2e-6);
  EXPECT_EQ(law.inversePermeability(0), 0.);
  EXPECT_NEAR(law.inversePermeability(0.3), 1.180758017492711e13, 1e-14 * 1.180758017492711e13);
  EXPECT_EQ(law.inversePermeability(1), infinity);
  // Sphericity 0.8 and Ergun's constant 150: 150 * 0.09 / (0.64 * 4e-12 * 0.343).
  hemo::KozenyCarmanPermeability ergun(2e-6, 0.8, 150);
  EXPECT_NEAR(ergun.inversePermeability(0.3), 1.537445335276968e13, 1e-14 * 1.537445335276968e13);
}

TEST(PermeabilityLaw, Davies) {
  // 1/K = 16 phi^1.5 (1 + 56 phi^3) / a^2: 16 * 0.1^1.5 * 1.056 / 2.5e-15.
  hemo::DaviesPermeability law(5e-8);
  EXPECT_EQ(law.inversePermeability(0), 0.);
  EXPECT_NEAR(law.inversePermeability(0.1), 2.1371937338481977e14, 1e-14 * 2.1371937338481977e14);
  // Wufsus et al. (Biophys. J. 2013) measured 1.2e-13 to 1.5e-16 m^2 for fibrin
  // gels with fibre volume fractions 0.02 to 0.54 (with fibre radii that vary
  // with the concentration); with a = 50 nm the law gives the same orders of
  // magnitude, 5.5e-14 and 4.0e-17 m^2.
  EXPECT_NEAR(1 / law.inversePermeability(0.02), 5.52e-14, 0.01e-14);
  EXPECT_NEAR(1 / law.inversePermeability(0.54), 4.01e-17, 0.01e-17);
}

TEST(PermeabilityLaw, Impermeable) {
  hemo::ImpermeableLaw law(0.6);
  EXPECT_EQ(law.inversePermeability(0.59), 0.);
  EXPECT_EQ(law.inversePermeability(0.6), infinity);
}

TEST(PermeabilityLaw, AllLawsAreNonDecreasing) {
  hemo::LinearPermeability linear(1e-15, 1);
  hemo::KozenyCarmanPermeability kozenyCarman(1e-6);
  hemo::DaviesPermeability davies(1e-7);
  hemo::ImpermeableLaw impermeable(0.5);
  for (const hemo::PermeabilityLaw * law :
       std::initializer_list<const hemo::PermeabilityLaw *>{&linear, &kozenyCarman, &davies, &impermeable}) {
    T previous = 0;
    for (int i = 0; i <= 100; i++) {
      const T value = law->inversePermeability(i / 100.);
      EXPECT_GE(value, previous) << law->name() << " at " << i / 100.;
      previous = value;
    }
  }
}

TEST(PermeabilityLaw, FromXML) {
  EXPECT_EQ(lawFrom("<component><name>f</name><permeabilityLaw>davies</permeabilityLaw>"
                    "<fibreRadius>5e-8</fibreRadius></component>")
                ->inversePermeability(0.1),
            hemo::DaviesPermeability(5e-8).inversePermeability(0.1));
  EXPECT_EQ(lawFrom("<component><permeabilityLaw>kozenyCarman</permeabilityLaw><diameter>2e-6</diameter>"
                    "<sphericity>0.8</sphericity><kozenyConstant>150</kozenyConstant></component>")
                ->inversePermeability(0.3),
            hemo::KozenyCarmanPermeability(2e-6, 0.8, 150).inversePermeability(0.3));
  EXPECT_DOUBLE_EQ(lawFrom("<component><permeabilityLaw>linear</permeabilityLaw><referencePermeability>1e-15"
                           "</referencePermeability><referenceSolidFraction>0.5</referenceSolidFraction></component>")
                       ->inversePermeability(0.5),
                   1e15);
  EXPECT_EQ(lawFrom("<component><permeabilityLaw>impermeable</permeabilityLaw><referenceSolidFraction>0.7"
                    "</referenceSolidFraction></component>")
                ->name(),
            "impermeable");
}

TEST(PermeabilityLaw, InvalidXMLIsFatal) {
  EXPECT_NE(errorOf("<component><permeabilityLaw>darcy</permeabilityLaw></component>").find("unknown law"),
            std::string::npos);
  EXPECT_NE(errorOf("<component><permeabilityLaw>davies</permeabilityLaw></component>").find("fibreRadius"),
            std::string::npos);
  EXPECT_NE(errorOf("<component><permeabilityLaw>davies</permeabilityLaw><fibreRadius>-1</fibreRadius></component>")
                .find("must be positive"),
            std::string::npos);
  EXPECT_NE(errorOf("<component><permeabilityLaw>davies</permeabilityLaw><fibreRadius>1e-7</fibreRadius>"
                    "<diameter>1e-6</diameter></component>")
                .find("unknown element <diameter>"),
            std::string::npos);
  EXPECT_NE(errorOf("<component><permeabilityLaw>impermeable</permeabilityLaw><referenceSolidFraction>1.5"
                    "</referenceSolidFraction></component>")
                .find("(0, 1]"),
            std::string::npos);
}
