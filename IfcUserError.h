///////////////////////////////////////////////////////////////////////
// IFC Extension for PGSuper
// Copyright © 1999-2026  Washington State Department of Transportation
//                        Bridge and Structures Office
//
// This program is free software; you can redistribute it and/or modify
// it under the terms of the Alternate Route Open Source License as
// published by the Washington State Department of Transportation,
// Bridge and Structures Office.
//
// This program is distributed in the hope that it will be useful, but
// distribution is AS IS, WITHOUT ANY WARRANTY; without even the implied
// warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See
// the Alternate Route Open Source License for more details.
//
// You should have received a copy of the Alternate Route Open Source
// License along with this program; if not, write to the Washington
// State Department of Transportation, Bridge and Structures Office,
// P.O. Box  47340, Olympia, WA 98503, USA or e-mail
// Bridge_Support@wsdot.wa.gov
///////////////////////////////////////////////////////////////////////
#pragma once

// The errors the IFC extension explains to users, and the one place that decides which exceptions those are

#include <optional>
#include <stdexcept>
#include <string>

// An error whose message is for users: a file that can't be found, read or written, or a mapping table, IDS or
// extension that can't be used. The message (UTF-8) says what's wrong and, where it can, what to do.
// CIfcMappingTableException and CIfcExtensionException are kinds of it.
class CIfcUserError : public std::runtime_error
{
public:
   using std::runtime_error::runtime_error;
};

// Returns the message (UTF-8) to show a user for an exception the IFC extension can explain:
// - its own errors (CIfcUserError and the kinds of it);
// - EAF's XUnwind and the application exceptions built on it, whose messages are written for users;
// - problems with the files users give it: JSON that doesn't parse, an IFC file IfcOpenShell can't read,
//   a file system error.
// Anything else is a bug and nothing is returned: the caller rethrows it ("throw;") so it goes on to the
// boundary, which logs it and tells the user an internal error occurred. (Rule zero: the messages of WBFL's
// own exceptions are for developers and never reach users.)
std::optional<std::string> FindUserMessage(const std::exception& e);
