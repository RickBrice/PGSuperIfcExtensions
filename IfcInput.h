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

#include "Georeferencing.h"
#include <EAF\EditableInput.h>

/// The data the IFC extension adds to a project, that the user edits. It joins the edits of the project (IEAFTransactions::JoinEdits),
/// so it is put back if an edit fails, and undone together with the project's own data.
///
/// The mapping tables and the round trip registry aren't here. They record what an import or export did, and aren't undone.
class CIfcInput : public WBFL::EAF::EditableInput
{
public:
   WBFL::EAF::EditPart<GeoreferencingData> Georeferencing{ *this };

protected:
   void Validate(WBFL::System::ValidationReport& report) const override
   {
      // The map conversion has no rules: it is only what an imported model had, and is exported exactly as it was
      if (Georeferencing->Name.IsEmpty())
         report.AddWarning(_T("IFC.Georeferencing.Crs"), _T("The coordinate reference system has no EPSG code. An exported IFC model isn't georeferenced correctly."));
   }
};
