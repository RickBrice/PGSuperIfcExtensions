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
#include "IfcImporter.h"
#include "IfcImporterException.h"
#include "IfcGeoreferencingImporter.h"
#include "IfcAlignmentImporter.h"
#include "IfcBridgeImporter.h"
#include "Units.h"
#include "ImportResults.h"
#include "IfcMappingTable.h"
#include "IfcProjectMappingTable.h"
#include "IfcTargetReader.h"

#include <EAF/AutoProgress.h>
#include <EAF/EAFExceptions.h>
#include <IFace/Project.h>
#include <iostream>

Float64 CIfcImporter::m_Precision = 0.001;
CIfcImportUnits CIfcImporter::m_Units;
std::unique_ptr<CIfcMappingTable> CIfcImporter::m_pMappingTable;
std::unique_ptr<CIfcTargetReader> CIfcImporter::m_pTargetReader;
CRoundTripRecorder CIfcImporter::m_RoundTripRecorder;

const CIfcTargetReader& CIfcImporter::GetTargetReader()
{
   ASSERT(m_pTargetReader); // only available during an import
   return *m_pTargetReader;
}

void CIfcImporter::ExcludeElements(const std::set<int>& ids)
{
   ASSERT(m_pTargetReader); // only available during an import
   m_pTargetReader->ExcludeElements(ids);
}

void CIfcImporter::LoadMappingTable()
{
   m_pTargetReader.reset();
   m_pMappingTable.reset();

   std::filesystem::path path(m_Options.mapping_file.GetString());
   m_pMappingTable = CIfcMappingTable::LoadActive(path, m_Options.mapping_source);
   m_pMappingTable->LogFiles();
   m_pTargetReader = std::make_unique<CIfcTargetReader>(*m_pMappingTable, m_Units);
}

CIfcImporter::CIfcImporter(std::shared_ptr<WBFL::EAF::Broker> pBroker) :
   m_pBroker(pBroker)
{
}

CIfcImporter::~CIfcImporter(void)
{
}

void CIfcImporter::InitUnits(ifcopenshell::file& file)
{
   WBFL::System::Logger::Info(_T("Initializing units and precision from IFC file."));
   auto geometric_representation_contexts = file.instances_by_type<IfcSchema::IfcGeometricRepresentationContext>();
   auto geometric_representation_context = (0 < geometric_representation_contexts.size()) ? geometric_representation_contexts.front() : IfcSchema::IfcGeometricRepresentationContext{};
#pragma Reminder("WORKING HERE - There could be multiple geometric representation contexts, how do we know if we have the right one?")
   if (geometric_representation_context && geometric_representation_context.Precision() != std::nullopt)
   {
      m_Precision = *(geometric_representation_context.Precision());
   }

   m_Units.Init(file);

   // Geometry is always in project units
   USES_CONVERSION;
   m_LengthUnit = WBFL::Units::Length(m_Units.GetConversionFactor({}, IfcSchema::IfcUnitEnum::IfcUnit_LENGTHUNIT), A2T(m_Units.GetProjectUnitName(IfcSchema::IfcUnitEnum::IfcUnit_LENGTHUNIT).c_str()));
   m_AngleUnit = WBFL::Units::Angle(m_Units.GetConversionFactor({}, IfcSchema::IfcUnitEnum::IfcUnit_PLANEANGLEUNIT), A2T(m_Units.GetProjectUnitName(IfcSchema::IfcUnitEnum::IfcUnit_PLANEANGLEUNIT).c_str()));
}

// Here is a good reference to redirecting cout
// https://stackoverflow.com/questions/4810516/c-redirecting-stdout
#include <mutex>
class ProgressStringBuf : public std::stringbuf
{
public:
    ProgressStringBuf() : _accum(""), _lineNum(0), m_pProgress(nullptr) {};
    void SetProgress(std::shared_ptr<IEAFProgress> pProgress) { m_pProgress = pProgress; }
protected:
    virtual std::streamsize xsputn(const char* s, std::streamsize num)
    {
        std::mutex m;
        std::lock_guard<std::mutex> lg(m);

        //// Prepend with the line number
        std::string str(s, (const uint32_t)num);
        //str = std::to_string(_lineNum) + ": " + str + "\r\n";

        //// Accumulate the latest text to the front
        //_accum = str + _accum;
        _accum = str;

        // Write to the Win32 dialog edit control.
        m_pProgress->UpdateMessage((LPCTSTR)(std::_tstring(_accum.begin(), _accum.end())).c_str());

        _lineNum++;
        return(num);
    }

private:
    std::string _accum;
    uint32_t _lineNum;
    std::shared_ptr<IEAFProgress> m_pProgress;
};

class ProgressStream : public std::ostream
{
public:
    ProgressStream() : std::ostream(&_progress) {};
    void SetProgress(std::shared_ptr<IEAFProgress> pProgress) { _progress.SetProgress(pProgress); }
private:
    ProgressStringBuf _progress;
};

bool CIfcImporter::ImportFromIFC(CString& strFilePath, CIfcImportOptions options)
{
   AFX_MANAGE_STATE(AfxGetStaticModuleState());
   USES_CONVERSION;


   m_Options = options;

   m_pOldLogStream = WBFL::System::Logger::SetOutput(&m_LogStream);
   // Whatever happens, the log mustn't be left with a stream that is gone
   auto restore = [this](void*) { WBFL::System::Logger::SetOutput(m_pOldLogStream); };
   std::unique_ptr<void, decltype(restore)> restoreLog(this, restore);

   bool bImported = true;
   try
   {

      WBFL::System::Logger::Info(_T("Starting IFC import from file"));

      // The mapping table first, so a table problem is reported before the model is read
      LoadMappingTable();
      m_RoundTripRecorder.Clear();

      std::unique_ptr<ifcopenshell::file> pFile = nullptr;

      GET_IFACE(IEAFProgress, pProgress);
      WBFL::EAF::AutoProgress ap(pProgress);

      auto del = [&](std::streambuf* p) {std::cout.rdbuf(p); };
      std::unique_ptr<std::streambuf, decltype(del)> origBuffer(std::cout.rdbuf(), del);
      ProgressStream p;
      p.SetProgress(pProgress);

      p.copyfmt(std::cout);
      std::cout.rdbuf(p.rdbuf());

      ifcopenshell::logger::root().set_output(&std::cout, &std::cout);

      pFile = std::make_unique<ifcopenshell::file>(T2A(strFilePath.GetBuffer()));

      if (!pFile->good())
      {
         IFC_THROW(_T("Unable to parse .ifc file"));
      }

      auto strSchemaName = pFile->schema()->name();
      if (strSchemaName == std::string("IFC4X3_ADD2"))
      {
         // One step in the Undo list. An exception, or a model that can't be used, puts everything back.
         GET_IFACE(IProjectEdit, pProjectEdit);
         auto edit = pProjectEdit->Edit(_T("Import IFC Model"));

         InitUnits(*pFile);

         auto import_georef_result = ImportGeoreferencing(*pFile);
         if (import_georef_result == ImportResult::Fail)
            bImported = false;

         auto import_alignment_result = ImportAlignment(*pFile);
         if (import_alignment_result == ImportResult::Fail)
            bImported = false;

         if (options.model_elements == CIfcImportOptions::ModelElements::AlignmentAndBridge)
         {
            pProjectEdit->UpdateAgents(); // the bridge is located with the new alignment

            auto import_result = ImportBridge(*pFile,import_alignment_result == ImportResult::NotFound);
            if (import_result == ImportResult::Fail || import_result == ImportResult::NotFound)
            {
               // the reasons are logged above. Say so at the end, where an interactive user looks first
               WBFL::System::Logger::Error(import_result == ImportResult::NotFound ? "IFC import failed: no bridge was imported (see the errors above)." : "IFC import failed: the bridge couldn't be imported (see the errors above).");
               bImported = false;
            }
            else
               RecordRoundTrip(*pFile, strFilePath);
         }

         // the project remembers the table, so its exports default to it. A command line import doesn't (it names the table)
         if (bImported && m_pMappingTable && options.interactive && options.model_elements == CIfcImportOptions::ModelElements::AlignmentAndBridge)
            RememberImportTable(m_pBroker, *m_pMappingTable);

         if (bImported || !options.interactive)
            edit.Commit();
      }
      else
      {
         IFC_THROW(_T("Schema not supported"));
      }
   }
    catch (CIfcImporterException& e)
    {
       std::_tostringstream os;
       os << _T("IFC import failed:\n") << e.What();
       WBFL::System::Logger::Error(os.str().c_str());
       bImported = false;
    }
    catch (const CIfcMappingTableException& e)
    {
       // the table can't be used. Don't fall back to another table, the results would differ without notice
       std::ostringstream os;
       os << "IFC import failed:\n" << e.what();
       WBFL::System::Logger::Error(os.str().c_str());
       bImported = false;
    }
    catch (const WBFL::EAF::XUnwind& e)
    {
       // the bridge can't be built from the model (PGS::XInput), or something can't be calculated for it
       WBFL::System::Logger::Error((_T("IFC import failed:\n") + e.GetUserMessage()).c_str());
       bImported = false;
    }
    catch (const std::exception& e)
    {
       // IfcOpenShell reports a model it can't read by throwing ifcopenshell::exception. Anything FindUserMessage
       // doesn't know is a bug: it goes on to the boundary, which logs it and reports an internal error
       auto message = FindUserMessage(e);
       if (!message)
          throw;
       WBFL::System::Logger::Error("IFC import failed:\n" + *message);
       bImported = false;
    }

    if (m_pTargetReader)
       m_pTargetReader->LogNotFoundSummary();

    WBFL::System::Logger::Info(_T("Done IFC import from file"));

    // the project keeps the log for the session (View > IFC Import Log)
    std::string log_text = m_LogStream.str();
    GET_IFACE(IIfcImportLog, pImportLog);
    pImportLog->SetImportLog(log_text, std::wstring(strFilePath.GetString()));

    if (m_Options.interactive)
    {
       CImportResults dlg(log_text, strFilePath);
       dlg.DoModal();
    }
    else if (!m_Options.log_file.IsEmpty())
    {
       std::ofstream log(m_Options.log_file.GetString());
       log << m_LogStream.str();
    }

    m_pTargetReader.reset();
    m_pMappingTable.reset();

   return bImported;
}

void CIfcImporter::RecordRoundTrip(ifcopenshell::file& file, const CString& strFilePath)
{
   // the project, site, and bridge parts are one each
   if (auto projects = file.instances_by_type<IfcSchema::IfcProject>(); !projects.empty())
      m_RoundTripRecorder.Record(roundtrip_key::Project(), projects.front().id());
   if (auto sites = file.instances_by_type<IfcSchema::IfcSite>(); !sites.empty())
      m_RoundTripRecorder.Record(roundtrip_key::Site(), sites.front().id());
   for (const auto& part : file.instances_by_type<IfcSchema::IfcBridgePart>())
   {
      if (!part.PredefinedType())
         continue;
      switch (*part.PredefinedType())
      {
      case IfcSchema::IfcBridgePartTypeEnum::IfcBridgePartType_SUPERSTRUCTURE: m_RoundTripRecorder.Record(roundtrip_key::Superstructure(), part.id()); break;
      case IfcSchema::IfcBridgePartTypeEnum::IfcBridgePartType_SUBSTRUCTURE: m_RoundTripRecorder.Record(roundtrip_key::Substructure(), part.id()); break;
      case IfcSchema::IfcBridgePartTypeEnum::IfcBridgePartType_DECK: m_RoundTripRecorder.Record(roundtrip_key::DeckPart(), part.id()); break;
      default: break;
      }
   }

   GET_IFACE(IBridgeDescription, pIBridgeDesc);
   auto registry = m_RoundTripRecorder.MakeRegistry(file, *pIBridgeDesc->GetBridgeDescription(), DescribeSourceModel(std::filesystem::path(strFilePath.GetString())));
   GET_IFACE(IIfcRoundTrip, pRoundTrip);
   pRoundTrip->SetRoundTripRegistry(registry);

   std::ostringstream os;
   os << "The project remembers " << registry.elements.size() << " elements of the IFC model, so an export can update a copy of it.";
   WBFL::System::Logger::Info(os.str());
}

CIfcImporter::ImportResult CIfcImporter::ImportGeoreferencing(ifcopenshell::file& file)
{
   return CIfcGeoreferencingImporter(*this).Import(file);
}

CIfcImporter::ImportResult CIfcImporter::ImportAlignment(ifcopenshell::file& file)
{
   return CIfcAlignmentImporter(*this).Import(file);
}

CIfcImporter::ImportResult CIfcImporter::ImportBridge(ifcopenshell::file& file,bool bDeriveAlignmentFromDeck)
{
   return CIfcBridgeImporter(*this).Import(file, bDeriveAlignmentFromDeck);
}
