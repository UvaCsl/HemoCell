/*
This file is part of the HemoCell library

HemoCell is developed and maintained by the Computational Science Lab
in the University of Amsterdam. Any questions or remarks regarding this library
can be sent to: info@hemocell.eu

When using the HemoCell library in scientific work please cite the
corresponding paper: https://doi.org/10.3389/fphys.2017.00563

The HemoCell library is free software: you can redistribute it and/or
modify it under the terms of the GNU Affero General Public License as
published by the Free Software Foundation, either version 3 of the
License, or (at your option) any later version.

The library is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU Affero General Public License for more details.

You should have received a copy of the GNU Affero General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/
/**
 * @file
 * Strict reading of configuration sections (`<porousMedium>`, `<scalars>`):
 * required and optional values, and unknown elements, with fatal errors that
 * name the subsystem and the element.
 */
#ifndef HEMO_XMLCHECKS_H
#define HEMO_XMLCHECKS_H

#include "config.h"
#include "error.h"

#include <set>
#include <sstream>
#include <stdexcept>
#include <string>

namespace hemo {
namespace xmlChecks {

/// @p text without surrounding whitespace.
inline std::string trimmed(const std::string & text) {
  const std::string::size_type first = text.find_first_not_of(" \t\n\r");
  if (first == std::string::npos) { return ""; }
  return text.substr(first, text.find_last_not_of(" \t\n\r") - first + 1);
}

/// The child @p name of @p element; a fatal error (prefixed with @p who) if it is missing or cannot be read.
template <typename V>
V readRequired(XMLElement & element, const char * name, const char * who) {
  try {
    return element[name].read<V>();
  } catch (const std::invalid_argument & error) { fatal(who, " ", error.what()); }
}

/// The child @p name of @p element, @p fallback if there is none; a fatal error if it cannot be read.
template <typename V>
V readOptional(XMLElement & element, const char * name, V fallback, const char * who) {
  if (!element.getOrig()->FirstChildElement(name)) { return fallback; }
  return readRequired<V>(element, name, who);
}

/// A fatal error for a child of @p element that is not in @p allowed: a
/// misspelt setting would otherwise be ignored without notice.
inline void checkChildren(XMLElement & element, const std::set<std::string> & allowed, const char * who) {
  for (tinyxml2::XMLElement * child = element.getOrig()->FirstChildElement(); child;
       child = child->NextSiblingElement()) {
    if (!allowed.count(child->Name())) {
      std::ostringstream names;
      for (const std::string & name : allowed) { names << " <" << name << ">"; }
      fatal(who, " ", element.path(), " has an unknown element <", child->Name(), ">; known:", names.str(), ".");
    }
  }
}

} // namespace xmlChecks
} // namespace hemo

#endif
