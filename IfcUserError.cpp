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
#include "stdafx.h"
#include "IfcUserError.h"
#include "Utf8.h"

#include <EAF\EAFExceptions.h>
#include <System\TextConversion.h>
#include <ifcparse/exception.h>
#include <nlohmann/json.hpp>
#include <filesystem>

std::optional<std::string> FindUserMessage(const std::exception& e)
{
   if (dynamic_cast<const CIfcUserError*>(&e) || dynamic_cast<const nlohmann::json::exception*>(&e) || dynamic_cast<const ifcopenshell::exception*>(&e))
      return std::string(e.what());

   if (auto unwind = dynamic_cast<const WBFL::EAF::XUnwind*>(&e))
      return ToUtf8(unwind->GetErrorMessage());

   if (dynamic_cast<const std::filesystem::filesystem_error*>(&e))
      return WBFL::System::ToUtf8(WBFL::System::FromUtf8(e.what())); // the standard library writes it in the ANSI code page

   return std::nullopt;
}
