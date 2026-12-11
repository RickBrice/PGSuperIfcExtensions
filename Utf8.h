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

// Conversions between PGSuper's wide strings and the UTF-8 strings of IfcOpenShell, IDS, and JSON

#include <atlconv.h>
#include <string>

inline std::string ToUtf8(LPCTSTR s)
{
   if (s == nullptr) return std::string();
   return std::string(CW2A(s, CP_UTF8));
}

inline std::string ToUtf8(const CString& s) { return ToUtf8((LPCTSTR)s); }
inline std::string ToUtf8(const std::wstring& s) { return ToUtf8(s.c_str()); }

inline CString Utf8ToCString(const std::string& text)
{
   return CString(CA2W(text.c_str(), CP_UTF8));
}
