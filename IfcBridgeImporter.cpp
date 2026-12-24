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
#include "IfcBridgeImporter.h"
#include "IfcImporter.h"
#include "Properties.h"
#include "IfcImporterException.h"
#include "Classifications.h"
#include "Utilities.h"
#include "IfcTargetReader.h"

#include "BeamSpacing.h"
#include "DeckRebar.h"
#include "DeckSlab.h"
#include "TrafficBarriers.h"
#include "RoadwaySection.h"
#include "Piers.h"
#include "Structures.h"
#include "Strands.h"
#include "LongitudinalRebar.h"
#include "Stirrups.h"
#include "SplicedGirders.h"
#include "GirderProfile.h"

#include <chrono>
#include <numeric>

#include <MFCTools\Prompts.h>
#include <EAF/EAFProgress.h>
#include <EAF/EAFDisplayUnits.h>
#include <boost/range/combine.hpp>
#include <psgLib/BridgeDescription2.h>
#include <psgLib/GirderLabel.h>
#include <psgLib/GirderLibraryEntry.h>
#include <psgLib/LibraryManager.h>
#include <psgLib/BeamFamilyManager.h>
#include <IFace/DocumentType.h>
#include <PGSuperCatCom.h>
#include <PGSpliceCatCom.h>
#include <iomanip>



CIfcBridgeImporter::CIfcBridgeImporter(CIfcImporter& importer) :
   m_Importer(importer)
{
}

namespace
{
   // A PGSplice template can have spliced girders: temporary supports, several segments per girder, closure joints,
   // and tendons. The import builds a girder group per span with one segment per girder (the PGSuper layout), so the
   // template is reduced to that first: its temporary supports (the segments meeting at them are joined) and tendons
   // are removed. Spans the import appends then get single-segment girders (CBridgeDescription2::AppendSpan).
   void ReduceToSingleSegmentGirders(CBridgeDescription2& bridge_desc)
   {
      IndexType nTendons = 0;
      for (GroupIndexType grpIdx = 0; grpIdx < bridge_desc.GetGirderGroupCount(); grpIdx++)
      {
         auto* pGroup = bridge_desc.GetGirderGroup(grpIdx);
         for (GirderIndexType gdrIdx = 0; gdrIdx < pGroup->GetGirderCount(); gdrIdx++)
         {
            auto* pGirder = pGroup->GetGirder(gdrIdx);
            nTendons += pGirder->GetPostTensioning()->GetDuctCount();
            pGirder->GetPostTensioning()->RemoveDucts();
            for (SegmentIndexType segIdx = 0; segIdx < pGirder->GetSegmentCount(); segIdx++)
            {
               auto& tendons = pGirder->GetSegment(segIdx)->Tendons;
               nTendons += tendons.GetDuctCount();
               tendons.RemoveDucts();
            }
         }
      }

      SupportIndexType nTemporarySupports = bridge_desc.GetTemporarySupportCount();
      while (0 < bridge_desc.GetTemporarySupportCount())
         bridge_desc.RemoveTemporarySupportByIndex(bridge_desc.GetTemporarySupportCount() - 1);

      // The template is a one-span bridge (IfcImportTemplate.spt), so after this its girders are single segments.
      // (Segments that meet at a pier can't be joined from here: CSplicedGirderData::JoinSegmentsAtPier is protected.)

      if (0 < nTendons || 0 < nTemporarySupports)
      {
         std::_tostringstream os;
         os << _T("The PGSplice template's ") << nTemporarySupports << _T(" temporary supports and ") << nTendons << _T(" tendons were removed. The import builds single-segment girders, one girder group per span.");
         WBFL::System::Logger::Info(os.str().c_str());
      }
   }
}

CIfcImporter::ImportResult CIfcBridgeImporter::Import(ifcopenshell::file& file, bool bDeriveAlignmentFromDeck)
{
   WBFL::System::Logger::Info(_T("Importing from bridge IFC file."));
   auto bridge = GetBridge(file);
   if (!bridge)
      return CIfcImporter::ImportResult::NotFound;
   auto& recorder = CIfcImporter::GetRoundTripRecorder();
   recorder.Record(roundtrip_key::Bridge(), bridge.id());

   if (bDeriveAlignmentFromDeck)
   {
      if (!DeriveAlignmentFromDeck(file))
      {
         WBFL::System::Logger::Error(_T("Failed to derive alignment from deck slab."));
         //IFC_THROW(_T("Failed to derive alignment from deck slab."));
         return CIfcImporter::ImportResult::Fail;
      }
   }

   // PGSuper models one structure: when the deck is structures side by side, the one on the alignment is imported
   select_structure(m_Importer.GetBroker(), file);

   // Spliced girders (girder assemblies of segments and closure joints, devdocs/PGSplicePlan.md S3) need PGSplice:
   // importing them as single-segment girders would be wrong
   GET_IFACE2(m_Importer.GetBroker(), IDocumentType, pDocType);
   bool bSpliced = false;
   if (auto nSpliced = count_spliced_girders(file); 0 < nSpliced)
   {
      if (!pDocType->IsPGSpliceDocument())
      {
         std::_tostringstream os;
         os << _T("The model has ") << nSpliced << _T(" spliced girders (girder assemblies of more than one segment, or closure joints). ")
            << _T("PGSuper models girders of one precast segment: import the model into a PGSplice project.");
         WBFL::System::Logger::Error(os.str().c_str());
         return CIfcImporter::ImportResult::Fail;
      }
      bSpliced = true;
   }

   // The girders from the model geometry. Their ends locate the abutments and piers when the bridge parts can't. Spliced
   // girders are girder lines of segments and closure joints; each segment is located
   std::vector<SplicedGirder> spliced_girders;
   std::vector<GirderCenterline> girder_centerlines;
   if (bSpliced)
   {
      spliced_girders = get_spliced_girders(m_Importer.GetBroker(), file);
      for (const auto& girder : spliced_girders)
         girder_centerlines.insert(girder_centerlines.end(), girder.segments.begin(), girder.segments.end());
   }
   else
   {
      girder_centerlines = get_girder_centerlines(m_Importer.GetBroker(), file);
   }

   //
   // Position the abutments and piers
   //
   auto supports = locate_supports(m_Importer.GetBroker(), file, girder_centerlines);
   if (supports.size() < 2)
   {
      WBFL::System::Logger::Error("The bridge needs at least two abutments and piers, and " + std::to_string(supports.size()) + " were found.");
      return CIfcImporter::ImportResult::Fail;
   }
   PierIndexType nPiers = supports.size();

   // The number of spans is from the modeled substructure. A number of spans property is only a cross check;
   // when it disagrees, the model is used and the conflict is reported (devdocs/MappingTablesDesign.md, G4)
   SpanIndexType nSpans = nPiers - 1;
   const auto& reader = CIfcImporter::GetTargetReader();
   if (auto reading = reader.Read("bridge.number_of_spans", bridge))
   {
      auto nSpansProperty = std::get<Int64>(reading->value);
      if (nSpansProperty != (Int64)nSpans)
      {
         std::ostringstream os;
         os << "The number of spans is " << nSpansProperty << " (" << reading->Source() << "), but the model has " << nPiers
            << " abutments and piers, so " << nSpans << " spans. The modeled substructure is used.";
         WBFL::System::Logger::Error(os.str());
      }
   }
   else
   {
      reader.ReportNotFound("bridge.number_of_spans", bridge, "the bridge");
   }

   // Get the existing bridge description. We are going to modify the bridge description with
   // information extracted from the IFC file.
   GET_IFACE2(m_Importer.GetBroker(),IBridgeDescription, pIBridgeDesc);
   auto bridge_desc = *(pIBridgeDesc->GetBridgeDescription());

   // the template's temporary support events and geometry, for the temporary supports of spliced girders
   TemporarySupportDefaults ts_defaults;
   if (pDocType->IsPGSpliceDocument())
   {
      ts_defaults = get_temporary_support_defaults(bridge_desc);
      ReduceToSingleSegmentGirders(bridge_desc);
   }

   // the girder groups, segment connections, and temporary supports of spliced girders
   SplicedFraming framing;
   if (bSpliced)
   {
      std::vector<Float64> stations;
      for (const auto& support : supports)
         stations.push_back(support.station);
      framing = get_spliced_framing(file, spliced_girders, stations);
   }

   // each span is a girder group, except that spliced girders continue over the piers inside their group
   SpanIndexType nSpansToAdd = nSpans - pIBridgeDesc->GetSpanCount();
   if (0 < nSpansToAdd)
   {
      for (SpanIndexType i = 0; i < nSpansToAdd; i++)
      {
         PierIndexType startPierIdx = bridge_desc.GetSpanCount(); // the pier at the start of the new span
         bool bCreateNewGroup = !bSpliced || framing.group_boundary[startPierIdx];
         bridge_desc.AppendSpan(nullptr, nullptr, bCreateNewGroup, 0);
      }
   }
   ASSERT(nPiers == bridge_desc.GetPierCount());

   // station and direction (if the model has it) of each pier, in order by station
   std::vector<Float64> pier_stations;
   std::vector<std::optional<Eigen::Vector2d>> referent_directions;
   for (const auto& support : supports)
   {
      for (auto part_id : support.part_ids)
         recorder.RecordPier(pier_stations.size(), part_id);
      pier_stations.push_back(support.station);
      referent_directions.push_back(support.referent_direction);
   }

   for (PierIndexType pierIdx = 0; pierIdx < nPiers; pierIdx++)
   {
      bridge_desc.GetPier(pierIdx)->SetStation(pier_stations[pierIdx]);
   }

   //
   // Girders
   //

   // The location of each girder determines its span and girder index. For spliced girders, the layout has the piece of
   // each girder line in each span; the segment layout has the segments of each group's girders
   GirderLayout layout, segment_layout;
   if (bSpliced)
   {
      layout = get_spliced_span_layout(spliced_girders, framing, pier_stations);
      segment_layout = get_spliced_segment_layout(spliced_girders, framing);
   }
   else
   {
      layout = get_girder_layout(file, girder_centerlines, pier_stations);
   }
   locate_bearings(m_Importer.GetBroker(), file, layout);
   for (const auto& girders : (bSpliced ? segment_layout : layout))
   {
      for (const auto& girder : girders)
         recorder.RecordGirder(CSegmentKey(girder.girder_key, girder.segment_index), girder.beam_id);
   }
   if (!bSpliced) // a spliced girder's span pieces aren't its segments; its bearings aren't recorded yet (S5)
   {
      for (const auto& girders : layout)
      {
         for (const auto& girder : girders)
         {
            CSegmentKey segmentKey(girder.girder_key, 0);
            for (auto end : { pgsTypes::metStart, pgsTypes::metEnd })
            {
               for (const auto& bearing : girder.bearings[end])
                  recorder.RecordBearing(segmentKey, end, bearing.id);
            }
         }
      }
   }

   bool bSameNumGirdersInAllSpans = std::all_of(layout.begin(), layout.end(), [&layout](const auto& girders) {return girders.size() == layout.front().size(); });
   for (SpanIndexType spanIdx = 0; spanIdx < nSpans; spanIdx++)
   {
      if (layout[spanIdx].size() < 2)
      {
         std::_tostringstream os;
         os << _T("Span ") << LABEL_SPAN(spanIdx) << _T(" has ") << layout[spanIdx].size() << _T(" girders. At least two are required. The default number of girders is used.");
         WBFL::System::Logger::Info(os.str().c_str());
      }
   }

   if (bSameNumGirdersInAllSpans && 2 <= layout.front().size())
   {
      bridge_desc.UseSameNumberOfGirdersInAllGroups(true);
      bridge_desc.SetGirderCount(layout.front().size());
   }
   else
   {
      bridge_desc.UseSameNumberOfGirdersInAllGroups(false);
      for (SpanIndexType spanIdx = 0; spanIdx < nSpans; spanIdx++)
      {
         if (2 <= layout[spanIdx].size())
            bridge_desc.GetGirderGroup(bridge_desc.GetSpan(spanIdx))->SetGirderCount(layout[spanIdx].size());
      }
   }

   // Spliced girders: the segment connections at the piers inside the groups, and the temporary supports (which split the
   // girders into their segments)
   if (bSpliced)
   {
      apply_spliced_framing(framing, ts_defaults, bridge_desc);

      // every girder of the model has its segments in the bridge description
      IndexType nMismatched = 0;
      for (const auto& segments : segment_layout)
      {
         std::map<CGirderKey, SegmentIndexType> nModelSegments;
         for (const auto& segment : segments)
            nModelSegments[segment.girder_key] = std::max(nModelSegments[segment.girder_key], segment.segment_index + 1);
         for (const auto& [girder_key, nSegments] : nModelSegments)
         {
            SegmentIndexType nBridgeSegments = 0;
            if (girder_key.groupIndex < bridge_desc.GetGirderGroupCount() && girder_key.girderIndex < bridge_desc.GetGirderGroup(girder_key.groupIndex)->GetGirderCount())
               nBridgeSegments = bridge_desc.GetGirderGroup(girder_key.groupIndex)->GetGirder(girder_key.girderIndex)->GetSegmentCount();
            if (nBridgeSegments != nSegments)
            {
               std::_tostringstream os;
               os << LABEL_GIRDER(girder_key) << _T(" of group ") << LABEL_GROUP(girder_key.groupIndex) << _T(" has ") << nSegments << _T(" segments in the model, and the girder groups, segment connections, and temporary supports make ")
                  << nBridgeSegments << _T(".");
               WBFL::System::Logger::Error(os.str().c_str());
               nMismatched++;
            }
         }
      }
      if (0 < nMismatched)
      {
         WBFL::System::Logger::Error(_T("The spliced girders can't be framed as they are in the model, so the bridge isn't imported."));
         return CIfcImporter::ImportResult::Fail;
      }
   }

   // Pier orientation. The CL pier directions are needed for spacing measured along the CL piers
   auto pier_directions = set_pier_orientation(m_Importer.GetBroker(), layout, pier_stations, referent_directions, bridge_desc);

   // Girder spacing at the pier lines, measured normal to the alignment and along the CL piers
   auto [start_spacing, end_spacing] = get_beam_spacing(m_Importer.GetBroker(), layout, pier_stations);
   auto [start_spacing_along_pier, end_spacing_along_pier] = get_beam_spacing(m_Importer.GetBroker(), layout, pier_stations, &pier_directions);

   // Uniform spacing if every span has girders and all of the spacings are the same, normal to the alignment
   // or along the CL piers. Normal to the alignment first so the datum doesn't change for bridges without skew.
   bool bAllSpansHaveGirders = std::all_of(layout.begin(), layout.end(), [](const auto& girders) {return 2 <= girders.size(); });
   auto uniform_spacing = [&](const Spacing& start, const Spacing& end) -> std::optional<Float64>
      {
         std::vector<Float64> all_spacings;
         for (SpanIndexType spanIdx = 0; spanIdx < nSpans; spanIdx++)
         {
            all_spacings.insert(all_spacings.end(), start.at(spanIdx).begin(), start.at(spanIdx).end());
            all_spacings.insert(all_spacings.end(), end.at(spanIdx).begin(), end.at(spanIdx).end());
         }
         if (!bAllSpansHaveGirders || all_spacings.empty())
            return std::nullopt;
         auto [min_spacing, max_spacing] = std::minmax_element(all_spacings.begin(), all_spacings.end());
         if (WBFL::Units::ConvertToSysUnits(1.0 / 16.0, WBFL::Units::Measure::Inch) < *max_spacing - *min_spacing)
            return std::nullopt;
         return std::accumulate(all_spacings.begin(), all_spacings.end(), 0.0) / all_spacings.size();
      };

   bool bUniformSpacing = false;
   for (auto [measurement, spacing, description] : { std::make_tuple(pgsTypes::MeasurementType::NormalToItem, uniform_spacing(start_spacing, end_spacing), _T("normal to the alignment")),
                                                     std::make_tuple(pgsTypes::MeasurementType::AlongItem, uniform_spacing(start_spacing_along_pier, end_spacing_along_pier), _T("along the CL piers")) })
   {
      if (!spacing)
         continue;

      bridge_desc.SetGirderSpacingType(pgsTypes::SupportedBeamSpacing::sbsUniform);
      bridge_desc.SetGirderSpacing(*spacing);
      bridge_desc.SetMeasurementType(measurement);
      bridge_desc.SetMeasurementLocation(pgsTypes::MeasurementLocation::AtPierLine);
      bUniformSpacing = true;

      std::_tostringstream os;
      os << _T("Uniform girder spacing ") << std::fixed << std::setprecision(3) << WBFL::Units::ConvertFromSysUnits(*spacing, WBFL::Units::Measure::Feet) << _T(" ft, measured ") << description << _T(" at the pier lines");
      WBFL::System::Logger::Info(os.str().c_str());
      break;
   }

   if (!bUniformSpacing)
   {
      bridge_desc.SetGirderSpacingType(pgsTypes::SupportedBeamSpacing::sbsGeneral);
   }

   for (SpanIndexType spanIdx = 0; bUniformSpacing == false && spanIdx < nSpans; spanIdx++)
   {
      if (layout[spanIdx].size() < 2)
         continue;

      auto pSpan = bridge_desc.GetSpan(spanIdx);
      for (auto [pPier, face, spacing] : { std::make_tuple(pSpan->GetPrevPier(), pgsTypes::Ahead, &start_spacing[spanIdx]), std::make_tuple(pSpan->GetNextPier(), pgsTypes::Back, &end_spacing[spanIdx]) })
      {
         if (pPier->IsInteriorPier())
            continue; // inside a girder group (spliced girders): the spacing is at the ends of the group
         auto girder_spacing = pPier->GetGirderSpacing(face);
         girder_spacing->SetMeasurementType(pgsTypes::MeasurementType::NormalToItem);
         girder_spacing->SetMeasurementLocation(pgsTypes::MeasurementLocation::AtPierLine);
         girder_spacing->ExpandAll();
         IndexType idx = 0;
         for (auto s : *spacing)
         {
            girder_spacing->SetGirderSpacing(idx++, s);
         }
      }
   }

   // the library entry of each girder: a spliced girder's from its segment closest to constant depth
   std::unique_ptr<GirderProfileReader> pSegmentReader;
   if (bSpliced)
   {
      pSegmentReader = std::make_unique<GirderProfileReader>(file);
      SetGirderProperties(file, bridge_desc, get_spliced_girder_layout(file, *pSegmentReader, spliced_girders, framing));

      // each segment's concrete and depth variation
      for (const auto& segments : segment_layout)
      {
         for (const auto& segment : segments)
         {
            auto beam = file.instance_by_id(segment.beam_id).as<IfcSchema::IfcBeam>();
            auto* pSegment = bridge_desc.GetGirderGroup(segment.girder_key.groupIndex)->GetGirder(segment.girder_key.girderIndex)->GetSegment(segment.segment_index);
            ReadConcreteStrengths(beam, pSegment);
         }
      }
      set_segment_variations(file, *pSegmentReader, segment_layout, pier_stations, bridge_desc);
      EnableVariableDepthSections(bridge_desc);
   }
   else
   {
      SetGirderProperties(file, bridge_desc, layout);
   }

   // Girder end distance and bearing offset normal to the CL pier
   set_end_distance_and_bearing_offset(m_Importer.GetBroker(), layout, pier_stations, pier_directions, bridge_desc);

   // Bearing data from the bearing geometry and properties
   set_bearing_data(m_Importer.GetBroker(), file, layout, bridge_desc);

   // Boundary conditions from the pier diaphragms and the support conditions
   set_boundary_conditions(m_Importer.GetBroker(), file, layout, pier_stations, pier_directions, bridge_desc);

   // Prestressing strands, after the library entries are set
   import_strands(m_Importer.GetBroker(), file, bSpliced ? segment_layout : layout, m_CreatedEntries, bridge_desc);

   // Girder bars, after the library entries are set (girders come with the entry's bars, which are replaced)
   {
      const auto& bar_layout = (bSpliced ? segment_layout : layout);
      GirderBars girder_bars(file, bar_layout);
      for (const auto& girders : bar_layout)
      {
         for (const auto& girder : girders)
         {
            if (!girder_bars.GetBars(girder.beam_id).empty())
               recorder.RecordBars(CSegmentKey(girder.girder_key, girder.segment_index), girder.beam_id);
         }
      }
      import_longitudinal_rebar(girder_bars, bridge_desc);
      import_stirrups(m_Importer.GetBroker(), girder_bars, bridge_desc);
   }

   ImportSlab(file, bridge_desc, layout, pier_stations);

   pIBridgeDesc->SetBridgeDescription(bridge_desc);

   RemoveUnusedTemplateEntries();

   Experiment(file);

   return CIfcImporter::ImportResult::Success;
}



void CIfcBridgeImporter::SetGirderProperties(ifcopenshell::file& file, CBridgeDescription2& bridge_desc, const GirderLayout& layout)
{
   USES_CONVERSION;

   // library entry for each girder
   m_pProfileReader = std::make_unique<GirderProfileReader>(file);
   std::map<CGirderKey, const GirderLibraryEntry*> library_entries;
   for (const auto& girders : layout)
   {
      if (girders.size() < 2)
         continue; // girder count wasn't set for this span

      for (const auto& girder : girders)
      {
         auto beam = file.instance_by_id(girder.beam_id).as<IfcSchema::IfcBeam>();
         library_entries[girder.girder_key] = GetGirderLibraryEntry(beam, girder);
      }
   }

   // where the girder sections came from
   if (!m_SectionSources.empty())
   {
      std::ostringstream os;
      os << "Girder sections:";
      for (const auto& [source, count] : m_SectionSources)
         os << (source == m_SectionSources.begin()->first ? " " : ", ") << count << (source.empty() ? " cut from the triangulated geometry" : " from the profile of an " + source);
      os << ".";
      WBFL::System::Logger::Info(os.str());
   }

   if (library_entries.empty())
      return;

   const GirderLibraryEntry* first_entry = library_entries.begin()->second;
   bool bSameGirder = std::all_of(library_entries.begin(), library_entries.end(), [first_entry](const auto& item) {return item.second == first_entry; });
   bridge_desc.UseSameGirderForEntireBridge(bSameGirder);

   // the entry and its name: PGSuper finds the entry by name when the project is loaded (SetGirderLibraryEntry
   // doesn't set the name, unlike CSplicedGirderData's). The entry first, since setting the name copies the entry's
   // shear and longitudinal reinforcement to the segments. Set with different girders too: PGSuper keeps a reference
   // to the bridge's entry either way, so the template's entry would otherwise stay in use
   bridge_desc.SetGirderLibraryEntry(first_entry);
   bridge_desc.SetGirderName(first_entry->GetName().c_str());

   bridge_desc.SetGirderFamilyName(first_entry->GetGirderFamilyName().c_str());

#pragma Reminder("WORKING HERE - This is assuming the first supported orientation. The IFC file doesn't have this information.")
   // should get the orientation from the girder geometry and then try to match it with the supported orientations
   // if no match, then log warning and use the default.
   auto factory = first_entry->GetBeamFactory();
   auto orientations = factory->GetSupportedGirderOrientation();
   bridge_desc.SetGirderOrientation(orientations.front());

   for (const auto& [girder_key, library_entry] : library_entries)
   {
      auto* pGirder = bridge_desc.GetGirderGroup(girder_key.groupIndex)->GetGirder(girder_key.girderIndex);
      if (!bSameGirder)
         pGirder->SetGirderLibraryEntry(library_entry);

      const auto& girder = layout[girder_key.groupIndex][girder_key.girderIndex];
      auto beam = file.instance_by_id(girder.beam_id).as<IfcSchema::IfcBeam>();
      ReadConcreteStrengths(beam, pGirder->GetSegment(girder.segment_index));
   }

   // The girders of a girder type group share a library entry (PGSuper checks it). With different entries, each run of
   // adjacent girders with the same entry is a group
   if (!bSameGirder)
   {
      for (GroupIndexType grpIdx = 0; grpIdx < bridge_desc.GetGirderGroupCount(); grpIdx++)
      {
         auto* pGroup = bridge_desc.GetGirderGroup(grpIdx);
         pGroup->ExpandAll();
         GirderIndexType nGirders = pGroup->GetGirderCount();
         for (GirderIndexType first = 0; first < nGirders; )
         {
            std::_tstring name(pGroup->GetGirder(first)->GetGirderName());
            GirderIndexType last = first;
            while (last + 1 < nGirders && name == pGroup->GetGirder(last + 1)->GetGirderName())
               last++;
            if (first < last)
               pGroup->Join(first, last, first);
            first = last + 1;
         }
      }
   }
}

void CIfcBridgeImporter::EnableVariableDepthSections(CBridgeDescription2& bridge_desc)
{
   // A spliced girder library entry allows segments of varying depth only if its variable depth section is enabled, and
   // then it doesn't allow constant depth (None): PGSplice changes a segment variation the entry doesn't allow to the
   // first it does (CBridgeDescription2::SetGirderLibraryEntry). So for a girder with segments that vary, the entry is
   // enabled (an entry this import created) and the girder's constant depth segments are linear with equal end heights
   GET_IFACE2(m_Importer.GetBroker(), ILibrary, pLibrary);
   auto& library = pLibrary->GetGirderLibrary();
   std::set<std::_tstring> enabled, not_enabled;
   for (GroupIndexType grpIdx = 0; grpIdx < bridge_desc.GetGirderGroupCount(); grpIdx++)
   {
      auto* pGroup = bridge_desc.GetGirderGroup(grpIdx);
      for (GirderIndexType gdrIdx = 0; gdrIdx < pGroup->GetGirderCount(); gdrIdx++)
      {
         auto* pGirder = pGroup->GetGirder(gdrIdx);
         SegmentIndexType nSegments = pGirder->GetSegmentCount();
         bool bVaries = false;
         for (SegmentIndexType segIdx = 0; segIdx < nSegments; segIdx++)
            bVaries |= (pGirder->GetSegment(segIdx)->GetVariationType() != pgsTypes::svtNone);
         if (!bVaries)
            continue;

         const GirderLibraryEntry* pEntry = pGirder->GetGirderLibraryEntry();
         if (!pEntry)
            pEntry = bridge_desc.GetGirderLibraryEntry();
         if (!pEntry)
            continue;
         std::_tstring name = pEntry->GetName();
         if (!pEntry->IsVariableDepthSectionEnabled())
         {
            if (m_CreatedEntries.contains(name) && enabled.insert(name).second)
            {
               GirderLibraryEntry entry(*pEntry);
               entry.EnableVariableDepthSection(true);
               library.UpdateEntry(entry, name.c_str());
               pEntry = pLibrary->GetGirderEntry(name.c_str());
            }
            else if (!m_CreatedEntries.contains(name))
            {
               not_enabled.insert(name);
               continue;
            }
         }

         for (SegmentIndexType segIdx = 0; segIdx < nSegments; segIdx++)
         {
            auto* pSegment = pGirder->GetSegment(segIdx);
            if (pSegment->GetVariationType() != pgsTypes::svtNone)
               continue;
            Float64 height = pSegment->GetBasicSegmentHeight();
            Float64 left_height = pSegment->GetVariationHeight(pgsTypes::sztLeftPrismatic);
            Float64 right_height = pSegment->GetVariationHeight(pgsTypes::sztRightPrismatic);
            Float64 bf = pSegment->GetVariationBottomFlangeDepth(pgsTypes::sztLeftPrismatic);
            pSegment->SetVariationType(pgsTypes::svtLinear);
            // the heights of the neighbors' matching ends were set by AdjustAdjacentSegment; else the library height
            pSegment->SetVariationParameters(pgsTypes::sztLeftPrismatic, 0.0, 0 < left_height ? left_height : height, bf);
            pSegment->SetVariationParameters(pgsTypes::sztRightPrismatic, 0.0, 0 < right_height ? right_height : height, bf);
         }
      }
   }

   for (const auto& name : enabled)
      WBFL::System::Logger::Info(_T("Library entry ") + name + _T(": variable depth section enabled, since the girders' segments vary in depth. Its constant depth segments are linear with equal end heights."));
   for (const auto& name : not_enabled)
      WBFL::System::Logger::Warning(_T("Library entry ") + name + _T(" doesn't allow variable depth sections, so the segments that vary in depth are constant depth (the entry isn't one this import created, so it isn't changed)."));
}

void CIfcBridgeImporter::ReadConcreteStrengths(IfcSchema::IfcBeam beam, CPrecastSegmentData* pSegment)
{
   auto beam_name = beam.Name().value_or("unnamed beam");
   const auto& reader = CIfcImporter::GetTargetReader();
   for (auto [target, label, pStrength] : { std::make_tuple("girder.fci", "f'ci", &pSegment->Material.Concrete.Fci),
                                            std::make_tuple("girder.fc", "f'c", &pSegment->Material.Concrete.Fc) })
   {
      if (auto reading = reader.Read(target, beam))
      {
         *pStrength = std::get<Float64>(reading->value);

         std::ostringstream os;
         os << label << " of " << beam_name << " = " << std::fixed << std::setprecision(3) << WBFL::Units::ConvertFromSysUnits(*pStrength, WBFL::Units::Measure::KSI) << " ksi, " << reading->Source();
         WBFL::System::Logger::Info(os.str());
      }
      else
      {
         reader.ReportNotFound(target, beam, beam_name);
      }
   }
}

std::string CIfcBridgeImporter::WhyNotImportable(ifcopenshell::file& file, IfcSchema::IfcBridge bridge)
{
   // must be the mapping table's bridge (the standard table: a girder bridge, IfcBridge.GIRDER)
   if (auto why_not = CIfcImporter::GetTargetReader().WhyNotMatched(ElementKind::Bridge, bridge); !why_not.empty())
      return why_not;

   // This check could be far less strict if we can assume the user provided us a PSG bridge.
   // If we can go from the girder line geometry and the girder name, mapped to a library entry,
   // that might be enough to actually do some work
   //if (!HasValidGirders(file, bridge))
   //   return "...";

   return "";
}

namespace
{
   // the number of each key, in the order the keys are first found
   using Counts = std::vector<std::pair<std::string, size_t>>;
   void count(Counts& counts, const std::string& key)
   {
      auto found = std::find_if(counts.begin(), counts.end(), [&key](const auto& c) {return c.first == key; });
      if (found == counts.end())
         counts.emplace_back(key, 1);
      else
         found->second++;
   }

   // e.g. "50 PIER, 6 ABUTMENT"
   std::string list_counts(const Counts& counts)
   {
      std::ostringstream os;
      for (const auto& [key, n] : counts)
         os << (&key == &counts.front().first ? "" : ", ") << n << " " << key;
      return os.str();
   }

}

void CIfcBridgeImporter::LogBridgeParts(ifcopenshell::file& file)
{
   auto parts = file.instances_by_type<IfcSchema::IfcBridgePart>();
   if (parts.empty())
   {
      WBFL::System::Logger::Info("The model has no IfcBridgePart (superstructure, abutments, piers, ...).");
   }
   else
   {
      Counts types, parents;
      for (auto& part : parts)
      {
         count(types, part.PredefinedType() ? IfcSchema::IfcBridgePartTypeEnum::ToString(*part.PredefinedType()) : "no PredefinedType");
         auto decomposes = part.Decomposes();
         count(parents, decomposes.empty() ? std::string("nothing") : DescribeElement(decomposes.front().RelatingObject()));
      }

      std::ostringstream os;
      os << "The model has " << parts.size() << " IfcBridgePart (" << list_counts(types) << "), aggregated by: " << list_counts(parents) << ".";
      WBFL::System::Logger::Info(os.str());
   }

   // where the girders are, since the import looks for them in the superstructure
   const auto& reader = CIfcImporter::GetTargetReader();
   if (auto* selector = reader.GetTable().GetSelector(ElementKind::Girder))
   {
      auto girders = reader.Select(ElementKind::Girder, file);
      Counts containers;
      for (const auto& girder : girders)
      {
         std::string container = "no spatial element";
         if (auto element = girder.as<IfcSchema::IfcElement>())
         {
            auto contained_in = element.ContainedInStructure();
            if (!contained_in.empty())
               container = DescribeElement(contained_in.front().RelatingStructure());
         }
         count(containers, container);
      }

      std::ostringstream os;
      os << "The model has " << girders.size() << " girders (" << selector->Describe() << ")";
      if (!girders.empty())
         os << ", contained in: " << list_counts(containers);
      os << ".";
      WBFL::System::Logger::Info(os.str());
   }
}

bool CIfcBridgeImporter::HasValidGirders(ifcopenshell::file& file, IfcSchema::IfcBridge bridge)
{
   if (HasValidGirdersByTPF(file, bridge))
      return true;

   if (HasValidGirdersByOther(file, bridge))
      return true;

   WBFL::System::Logger::Info(_T("One or more beams in the superstructure could not be identified as precast, prestressed concrete."));

   return false;
}

bool CIfcBridgeImporter::HasValidGirdersByTPF(ifcopenshell::file& file, IfcSchema::IfcBridge bridge)
{
   auto superstructure = GetBridgePart(file, IfcSchema::IfcBridgePartTypeEnum::IfcBridgePartType_SUPERSTRUCTURE);

   auto beams = file.instances_by_type<IfcSchema::IfcBeam>();
   bool valid_beams = true;
   for (auto& beam : beams)
   {
      // beam must be contained in the spatial structure of the superstructure
      auto related_elements = beam.ContainedInStructure();
      if (!related_elements.empty())
      {
         for (auto& related_element : related_elements)
         {
            if (related_element.RelatingStructure() != superstructure)
               continue;
         }
      }
      else
      {
         continue; // not in a spatial structure
      }

      // beam must be IfcBeam.BEAM
      auto predefined_type = GetPredefinedType<IfcSchema::IfcBeam, IfcSchema::IfcBeamType, IfcSchema::IfcBeamTypeEnum::Value>(beam);
      if (predefined_type.value_or(IfcSchema::IfcBeamTypeEnum::IfcBeamType_NOTDEFINED) == IfcSchema::IfcBeamTypeEnum::IfcBeamType_BEAM)
      {
         // beams must be classified as precast girders
         const auto& reader = CIfcImporter::GetTargetReader();
         auto assembly_place = reader.Read("girder.assembly_place", beam);
         auto casting_method = reader.Read("girder.casting_method", beam);

         // level 1 check - if there is an assembly_place and casting_method, use that for the determination
         // otherwise use the more specific usBridge classification
         if (assembly_place && casting_method)
         {
            bool is_factory_assembled = (std::get<std::string>(assembly_place->value) == std::string("FACTORY"));
            bool is_precast = (std::get<std::string>(casting_method->value) == std::string("PRECAST"));

            if (!is_factory_assembled || !is_precast)
            {
               valid_beams = false;
               break;
            }
         }
         else
         {
            // This is not a great requirement - TPF has decided that this is the only way to determine if a beam is prestressed concrete
            // I think we are going to find that many don't use this classification
            if (!HasClassification<IfcSchema>(beam, "GirderPrestressedConcrete"))
            {
               valid_beams = false;
               break;
            }
         }
      }
   }

   return valid_beams;
}

bool CIfcBridgeImporter::HasValidGirdersByOther(ifcopenshell::file& file, IfcSchema::IfcBridge bridge)
{
   // This function attempts to determine if all the beams in the superstructure are precast concrete.
   // The basic idea is that the beams are IfcElementAssembly and they are factory assembled girders.
   // A factory assembled girder alone is not enough to claim the girders are precast concrete.
   //
   // This function may be a bad idea... keep it for now, but be skeptical
   auto superstructure = GetBridgePart(file, IfcSchema::IfcBridgePartTypeEnum::IfcBridgePartType_SUPERSTRUCTURE);

   auto element_assemblies = file.instances_by_type<IfcSchema::IfcElementAssembly>();
   bool valid_beams = true;
   for (auto& element_assembly : element_assemblies)
   {
      // beam must be contained in the spatial structure of the superstructure
      auto related_elements = element_assembly.ContainedInStructure();
      if (!related_elements.empty())
      {
         for (auto& related_element : related_elements)
         {
            if (related_element.RelatingStructure() != superstructure)
               continue;
         }
      }
      else
      {
         continue; // not in a spatial structure
      }

      auto assembly_place = element_assembly.AssemblyPlace();
      bool is_factory_assembled = (assembly_place.value_or(IfcSchema::IfcAssemblyPlaceEnum::IfcAssemblyPlace_NOTDEFINED) == IfcSchema::IfcAssemblyPlaceEnum::IfcAssemblyPlace_FACTORY);

      auto predefined_type = GetPredefinedType<IfcSchema::IfcElementAssembly, IfcSchema::IfcElementAssemblyType, IfcSchema::IfcElementAssemblyTypeEnum::Value>(element_assembly);
      bool is_girder = (predefined_type.value_or(IfcSchema::IfcElementAssemblyTypeEnum::IfcElementAssemblyType_NOTDEFINED) == IfcSchema::IfcElementAssemblyTypeEnum::IfcElementAssemblyType_GIRDER);
      if (!is_factory_assembled || !is_girder)
      {
         valid_beams = false;
         break;
      }
   }

   return valid_beams;
}

IfcSchema::IfcBridge CIfcBridgeImporter::GetBridge(ifcopenshell::file& file)
{
   USES_CONVERSION;

   auto bridges = file.instances_by_type<IfcSchema::IfcBridge>();

   if (bridges.empty())
   {
      WBFL::System::Logger::Error("The model has no IfcBridge, so there's no bridge to import. PGSuper imports an IfcBridge that aggregates the bridge parts (superstructure, abutments, piers).");
      LogBridgeParts(file);
   }
   else
   {
      std::vector<IfcSchema::IfcBridge> valid_bridges;
      std::vector<std::pair<IfcSchema::IfcBridge, std::string>> other_bridges; // and why they aren't the table's bridge
      for (auto& bridge : bridges)
      {
         if (auto why_not = WhyNotImportable(file, bridge); why_not.empty())
            valid_bridges.push_back(bridge);
         else
            other_bridges.emplace_back(bridge, why_not);
      }

      // When no IfcBridge is the mapping table's bridge (e.g. a girder bridge with PredefinedType NOTDEFINED), the others
      // are imported as if they were, since models often leave the bridge type out. The girders, piers, and deck are
      // found by their own roles, and the log says how the bridge differs
      for (const auto& [bridge, why_not] : other_bridges)
      {
         if (valid_bridges.empty())
            WBFL::System::Logger::Warning(DescribeElement(bridge) + " isn't the bridge the mapping table describes: " + why_not + ". No IfcBridge is, so it's imported as if it were.");
         else
            WBFL::System::Logger::Info(DescribeElement(bridge) + " isn't imported: " + why_not + ".");
      }
      if (valid_bridges.empty())
      {
         for (const auto& [bridge, why_not] : other_bridges)
            valid_bridges.push_back(bridge);
      }

      if (valid_bridges.size() == 0)
      {
         WBFL::System::Logger::Error("The model has no bridge that can be imported.");
         LogBridgeParts(file);
      }
      else
      {
         int result = 0;
         if (1 < valid_bridges.size())
         {
            // only prompt if there is more than one bridge
            std::ostringstream os;
            for (auto bridge : valid_bridges)
            {
               auto strLabel = (bridge.Name() ? *(bridge.Name()) : bridge.Description() ? *(bridge.Description()) : "Unnamed");
               os << strLabel << std::endl;
            }

            if (m_Importer.IsInteractive())
            {
               result = AfxChoose(_T("Select Bridge"), _T("Select bridge to import"), A2T(os.str().c_str()), 0, TRUE);
               if (result < 0)
               {
                  WBFL::System::Logger::Error("No bridge was chosen, so none is imported.");
                  return {};
               }
            }
            else
            {
               WBFL::System::Logger::Info(_T("IFC model contains more than one bridge. Importing the first bridge."));
            }
         }

         return valid_bridges[result];
      }
   }

   return {};
}

void CIfcBridgeImporter::ImportSlab(ifcopenshell::file& file, CBridgeDescription2& bridge_desc, const GirderLayout& layout, const std::vector<Float64>& pier_stations)
{
   if (get_slab_id(file) == 0)
      return; // no deck
   CIfcImporter::GetRoundTripRecorder().Record(roundtrip_key::Deck(), get_slab_id(file));

   auto slabs = get_deck_meshes(m_Importer.GetBroker(), file);
   if (slabs.empty())
      return; // keep the default deck
   auto deck = std::make_optional(slabs.size() == 1 ? slabs.front() : combine_meshes(slabs));

   auto* pDeck = bridge_desc.GetDeckDescription();

   // Stay-in-place deck panels are not supported yet
   pDeck->SetDeckType(pgsTypes::sdtCompositeCIP);

   // plan view shape
   auto deck_points = get_deck_edge_points(m_Importer.GetBroker(), slabs, *deck);
   if (!deck_points.empty())
      pDeck->DeckEdgePoints = deck_points;

   // the profile (when the alignment has none) and the roadway section, from the top of the deck, then the traffic
   // barriers, which PGSuper places at the edges of the deck turned to the roadway's slope there
   import_profile(m_Importer.GetBroker(), *deck, pier_stations, !m_Importer.HasProfile());
   import_roadway_section(m_Importer.GetBroker(), *deck, pier_stations);
   auto barriers = get_barrier_meshes(m_Importer.GetBroker(), file);
   import_traffic_barriers(m_Importer.GetBroker(), *deck, barriers, pier_stations, bridge_desc);

   // cross section, measured with the haunches, which may be separate from the deck slab
   auto deck_concrete = get_deck_concrete_mesh(m_Importer.GetBroker(), file);
   auto section = analyze_deck_section(m_Importer.GetBroker(), deck_concrete ? *deck_concrete : *deck, layout, pier_stations, bridge_desc);

   auto log_length = [](LPCTSTR name, Float64 value)
      {
         std::_tostringstream os;
         os << name << _T(" ") << std::fixed << std::setprecision(3) << WBFL::Units::ConvertFromSysUnits(value, WBFL::Units::Measure::Inch) << _T(" in (from deck geometry)");
         WBFL::System::Logger::Info(os.str().c_str());
      };
   auto log_default = [](LPCTSTR name)
      {
         std::_tostringstream os;
         os << name << _T(" could not be measured from the deck geometry. The default is used.");
         WBFL::System::Logger::Info(os.str().c_str());
      };

   // A deck depth property is a cross check: geometry wins and a conflict is reported (D1).
   // The property is used when the depth can't be measured from the geometry
   auto deck_slab = file.instance_by_id(get_slab_id(file)).as<IfcSchema::IfcObject>();
   const auto& reader = CIfcImporter::GetTargetReader();
   auto depth_reading = reader.Read("deck.gross_depth", deck_slab);
   if (section.gross_depth)
   {
      pDeck->GrossDepth = *section.gross_depth;
      log_length(_T("Deck gross depth"), *section.gross_depth);

      if (depth_reading)
      {
         Float64 property_depth = std::get<Float64>(depth_reading->value);
         const Float64 tolerance = WBFL::Units::ConvertToSysUnits(1.0 / 8.0, WBFL::Units::Measure::Inch);
         if (!IsEqual(property_depth, *section.gross_depth, tolerance))
         {
            std::ostringstream os;
            os << std::fixed << std::setprecision(3) << "The deck gross depth is " << WBFL::Units::ConvertFromSysUnits(property_depth, WBFL::Units::Measure::Inch)
               << " in (" << depth_reading->Source() << "), but measures " << WBFL::Units::ConvertFromSysUnits(*section.gross_depth, WBFL::Units::Measure::Inch)
               << " in from the deck geometry. The geometry is used.";
            WBFL::System::Logger::Warning(os.str());
         }
      }
   }
   else if (depth_reading)
   {
      pDeck->GrossDepth = std::get<Float64>(depth_reading->value);
      std::ostringstream os;
      os << std::fixed << std::setprecision(3) << "Deck gross depth " << WBFL::Units::ConvertFromSysUnits(pDeck->GrossDepth, WBFL::Units::Measure::Inch)
         << " in (" << depth_reading->Source() << "). It couldn't be measured from the deck geometry.";
      WBFL::System::Logger::Info(os.str());
   }
   else
   {
      log_default(_T("Deck gross depth"));
   }

   for (auto side : { pgsTypes::stLeft, pgsTypes::stRight })
   {
      LPCTSTR strSide = (side == pgsTypes::stLeft ? _T("Left") : _T("Right"));
      std::_tstring edge_name = std::_tstring(strSide) + _T(" overhang edge depth");
      if (section.edge_depth[side])
      {
         pDeck->OverhangEdgeDepth[side] = *section.edge_depth[side];
         log_length(edge_name.c_str(), *section.edge_depth[side]);
      }
      else
      {
         log_default(edge_name.c_str());
      }

      std::_tstring taper_name = std::_tstring(strSide) + _T(" overhang taper");
      if (section.overhang_taper[side])
      {
         pDeck->OverhangTaper[side] = *section.overhang_taper[side];
         static const std::map<pgsTypes::DeckOverhangTaper, LPCTSTR> taper_names{
            {pgsTypes::dotNone, _T("none")},
            {pgsTypes::dotTopTopFlange, _T("taper to top of girder top flange")},
            {pgsTypes::dotBottomTopFlange, _T("taper to bottom of girder top flange")} };
         std::_tostringstream os;
         os << taper_name << _T(": ") << taper_names.at(*section.overhang_taper[side]) << _T(" (from deck geometry)");
         WBFL::System::Logger::Info(os.str().c_str());
      }
      else
      {
         log_default(taper_name.c_str());
      }
   }

   if (section.haunch_shape)
   {
      pDeck->HaunchShape = *section.haunch_shape;
      WBFL::System::Logger::Info(*section.haunch_shape == pgsTypes::hsSquare ? _T("Haunch shape: square (from deck geometry)") : _T("Haunch shape: filleted (from deck geometry)"));
      if (section.fillet)
      {
         bridge_desc.SetFillet(*section.fillet);
         log_length(_T("Fillet"), *section.fillet);
      }
   }
   else
   {
      WBFL::System::Logger::Info(_T("The haunches are not part of the deck geometry. The default haunch shape and fillet are used."));
   }

   // Slab offset ("A" dimension) at CL bearings. PGSuper requires at least the gross slab depth plus the fillet (plus the
   // panel depth for stay-in-place panels). The measured slab offsets are kept: when one is smaller, the fillet is reduced
   // to the thinnest haunch in the model (with square haunches, the fillet is the template's, not the model's). Only a
   // slab offset less than the deck itself, which no fillet fits, is raised
   auto slab_offset = section.slab_offset;
   std::optional<Float64> min_measured;
   for (const auto& girders : slab_offset)
   {
      for (const auto& ends : girders)
      {
         for (const auto& value : ends)
         {
            if (value)
               min_measured = min_measured ? Min(*min_measured, *value) : *value;
         }
      }
   }

   if (min_measured && IsLT(*min_measured, bridge_desc.GetMinSlabOffset()))
   {
      Float64 fillet = bridge_desc.GetFillet();
      Float64 deck_depth = bridge_desc.GetMinSlabOffset() - fillet; // gross slab depth, and panels
      Float64 thinnest_haunch = Max(0.0, *min_measured - deck_depth);
      bridge_desc.SetFillet(thinnest_haunch);

      std::ostringstream os;
      os << std::fixed << std::setprecision(3) << "The smallest slab offset measured, " << WBFL::Units::ConvertFromSysUnits(*min_measured, WBFL::Units::Measure::Inch)
         << " in, is less than PGSuper's minimum, the gross slab depth plus the fillet (" << WBFL::Units::ConvertFromSysUnits(deck_depth, WBFL::Units::Measure::Inch)
         << " + " << WBFL::Units::ConvertFromSysUnits(fillet, WBFL::Units::Measure::Inch) << " in). The fillet is reduced to "
         << WBFL::Units::ConvertFromSysUnits(thinnest_haunch, WBFL::Units::Measure::Inch) << " in, the thinnest haunch in the model, so the measured slab offsets are kept.";
      WBFL::System::Logger::Warning(os.str());
   }

   const Float64 min_slab_offset = bridge_desc.GetMinSlabOffset();
   IndexType nRaised = 0;
   Float64 max_raise = 0.0;
   std::vector<Float64> all_slab_offsets;
   for (auto& girders : slab_offset)
   {
      for (auto& ends : girders)
      {
         for (auto& value : ends)
         {
            if (!value)
               continue;

            if (IsLT(*value, min_slab_offset))
            {
               nRaised++;
               max_raise = Max(max_raise, min_slab_offset - *value);
               value = min_slab_offset;
            }
            all_slab_offsets.push_back(*value);
         }
      }
   }

   if (0 < nRaised)
   {
      std::ostringstream os;
      os << std::fixed << std::setprecision(3) << "The slab offset measured at " << nRaised << " girder end(s) is less than the gross slab depth ("
         << WBFL::Units::ConvertFromSysUnits(min_slab_offset, WBFL::Units::Measure::Inch) << " in). It is raised to the slab depth (by up to "
         << WBFL::Units::ConvertFromSysUnits(max_raise, WBFL::Units::Measure::Inch) << " in).";
      WBFL::System::Logger::Warning(os.str());
   }

   if (all_slab_offsets.empty())
   {
      log_default(_T("Slab offset"));

      // the template's slab offset may be less than the minimum for the imported deck. It isn't the model's, so it's the
      // one that changes (the fillet may have been measured)
      if (bridge_desc.GetSlabOffsetType() == pgsTypes::sotBridge && IsLT(bridge_desc.GetSlabOffset(), min_slab_offset))
      {
         std::ostringstream os;
         os << std::fixed << std::setprecision(3) << "The default slab offset " << WBFL::Units::ConvertFromSysUnits(bridge_desc.GetSlabOffset(), WBFL::Units::Measure::Inch)
            << " in is less than PGSuper's minimum, the gross slab depth plus the fillet. It is raised to the minimum, "
            << WBFL::Units::ConvertFromSysUnits(min_slab_offset, WBFL::Units::Measure::Inch) << " in.";
         WBFL::System::Logger::Warning(os.str());
         bridge_desc.SetSlabOffset(min_slab_offset);
      }
      return;
   }

   bridge_desc.SetHaunchInputDepthType(pgsTypes::hidACamber);

   if (section.slab_offset_extrapolated)
      WBFL::System::Logger::Info(_T("The deck doesn't extend over some bearings (e.g. integral abutments). The slab offset at those bearings is extrapolated from where the deck is over the girder."));

   const Float64 tolerance = WBFL::Units::ConvertToSysUnits(1.0 / 16.0, WBFL::Units::Measure::Inch);
   auto spread = [](const std::vector<Float64>& values) {auto [lo, hi] = std::minmax_element(values.begin(), values.end()); return *hi - *lo; };
   auto average = [](const std::vector<Float64>& values) {return std::accumulate(values.begin(), values.end(), 0.0) / values.size(); };

   // slab offsets on each bearing line (pier face)
   std::map<std::pair<PierIndexType, pgsTypes::PierFaceType>, std::vector<Float64>> bearing_lines;
   for (SpanIndexType spanIdx = 0; spanIdx < slab_offset.size(); spanIdx++)
   {
      for (const auto& ends : slab_offset[spanIdx])
      {
         if (ends[pgsTypes::metStart]) bearing_lines[{spanIdx, pgsTypes::Ahead}].push_back(*ends[pgsTypes::metStart]);
         if (ends[pgsTypes::metEnd]) bearing_lines[{spanIdx + 1, pgsTypes::Back}].push_back(*ends[pgsTypes::metEnd]);
      }
   }

   // spliced girders: the slab offsets are measured at the ends of the girders' pieces of the spans, not at the segment
   // ends, so per-segment and per-bearing-line slab offsets aren't set yet. The average is used for the bridge
   bool bSpliced = std::any_of(layout.begin(), layout.end(), [](const auto& girders) {
      return std::any_of(girders.begin(), girders.end(), [](const auto& g) {return g.continuous[pgsTypes::metStart] || g.continuous[pgsTypes::metEnd] || 0 < g.segment_index; }); });
   if (bSpliced && tolerance < spread(all_slab_offsets))
   {
      auto [lo, hi] = std::minmax_element(all_slab_offsets.begin(), all_slab_offsets.end());
      bridge_desc.SetSlabOffsetType(pgsTypes::sotBridge);
      bridge_desc.SetSlabOffset(average(all_slab_offsets));
      std::ostringstream os;
      os << std::fixed << std::setprecision(3) << "The slab offset varies (" << WBFL::Units::ConvertFromSysUnits(*lo, WBFL::Units::Measure::Inch) << " to "
         << WBFL::Units::ConvertFromSysUnits(*hi, WBFL::Units::Measure::Inch) << " in). Slab offsets at the segment ends of spliced girders aren't imported yet, so the average is used for the bridge.";
      WBFL::System::Logger::Warning(os.str());
      log_length(_T("Slab offset for the bridge"), average(all_slab_offsets));
   }
   else if (spread(all_slab_offsets) <= tolerance)
   {
      bridge_desc.SetSlabOffsetType(pgsTypes::sotBridge);
      bridge_desc.SetSlabOffset(average(all_slab_offsets));
      log_length(_T("Slab offset for the bridge"), average(all_slab_offsets));
   }
   else if (std::all_of(bearing_lines.begin(), bearing_lines.end(), [&](const auto& item) {return spread(item.second) <= tolerance; }))
   {
      bridge_desc.SetSlabOffsetType(pgsTypes::sotBearingLine);
      for (const auto& [key, values] : bearing_lines)
      {
         auto [pierIdx, face] = key;
         bridge_desc.GetPier(pierIdx)->SetSlabOffset(face, average(values));
         std::_tostringstream os;
         os << _T("Slab offset at ") << LABEL_PIER(pierIdx) << (face == pgsTypes::Back ? _T(" back") : _T(" ahead"));
         log_length(os.str().c_str(), average(values));
      }
   }
   else
   {
      bridge_desc.SetSlabOffsetType(pgsTypes::sotSegment);
      for (SpanIndexType spanIdx = 0; spanIdx < slab_offset.size(); spanIdx++)
      {
         for (GirderIndexType gdrIdx = 0; gdrIdx < slab_offset[spanIdx].size(); gdrIdx++)
         {
            const auto& ends = slab_offset[spanIdx][gdrIdx];
            if (layout[spanIdx].size() < 2)
               continue; // girders weren't imported for this span

            auto* pSegment = bridge_desc.GetGirderGroup(bridge_desc.GetSpan(spanIdx))->GetGirder(gdrIdx)->GetSegment(0);
            for (auto end : { pgsTypes::metStart, pgsTypes::metEnd })
            {
               if (ends[end])
                  pSegment->SetSlabOffset(end, *ends[end]);
            }
         }
      }
      WBFL::System::Logger::Info(_T("Slab offset varies by girder. The slab offset is set for each segment (from deck and girder geometry)."));
   }

   // the deck reinforcement, as lump sums
   import_deck_rebar(m_Importer.GetBroker(), file, *deck, pier_stations, bridge_desc);
}

namespace
{
   // upper case letters and digits only, so "WF66G", "wf 66 g" and "WF-66G" compare equal
   std::string normalize_girder_name(const std::string& name)
   {
      std::string result;
      for (auto c : name)
      {
         if (std::isalnum(static_cast<unsigned char>(c)))
            result.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
      }
      return result;
   }

   // similarity of two normalized names in the range [0,1], based on the longest common substring
   double girder_name_similarity(const std::string& a, const std::string& b)
   {
      if (a.empty() || b.empty())
         return 0.0;

      std::vector<size_t> prev(b.size() + 1, 0), curr(b.size() + 1, 0);
      size_t longest = 0;
      for (size_t i = 1; i <= a.size(); i++)
      {
         for (size_t j = 1; j <= b.size(); j++)
         {
            curr[j] = (a[i - 1] == b[j - 1]) ? prev[j - 1] + 1 : 0;
            longest = std::max(longest, curr[j]);
         }
         std::swap(prev, curr);
      }
      return (double)longest / (double)std::max(a.size(), b.size());
   }

}

std::vector<std::string> CIfcBridgeImporter::GetGirderTypeNames(IfcSchema::IfcBeam beam)
{
   // The names that identify the girder type, from the locations of girder.type_names in the mapping table, in table order
   std::vector<std::string> names;
   for (const auto& reading : CIfcImporter::GetTargetReader().ReadAll("girder.type_names", beam))
   {
      // skip generic words that say nothing about the girder type
      static const std::set<std::string> generic{ "", "NULL", "BEAM", "GIRDER", "NOTDEFINED", "USERDEFINED" };
      const auto& name = std::get<std::string>(reading.value);
      if (generic.find(normalize_girder_name(name)) == generic.end())
         names.push_back(name);
   }
   return names;
}

const GirderLibraryEntry* CIfcBridgeImporter::MatchLibraryEntry(const std::string& beam_name, const std::vector<std::string>& girder_type_names, const SectionMeasures& section)
{
   USES_CONVERSION;
   GET_IFACE2_NOCHECK(m_Importer.GetBroker(), ILibrary, pLibrary); // not used when the library sections are cached and nothing matches
   GET_IFACE2(m_Importer.GetBroker(), ILibraryNames, pLibNames);
   std::vector<std::_tstring> library_names;
   pLibNames->EnumGirderNames(&library_names); // all girder families

   std::set<std::string> normalized_type_names;
   for (const auto& name : girder_type_names)
      normalized_type_names.insert(normalize_girder_name(name));

   // the library entries whose sections match, and the closest entry
   std::vector<std::pair<std::_tstring, double>> matches; // name, difference
   std::_tstring closest_name;
   double closest_difference = DBL_MAX;
   std::vector<std::string> closest_differences;
   std::_tstring named_entry; // a library entry with one of the girder type names
   std::vector<std::string> named_differences;
   std::vector<std::pair<double, std::_tstring>> ranked; // difference, name
   std::vector<std::string> template_entries;
   for (const auto& library_name : library_names)
   {
      if (!IsUsableLibraryEntry(library_name))
      {
         template_entries.push_back(T2A(library_name.c_str()));
         continue;
      }

      auto found = m_LibrarySections.find(library_name);
      if (found == m_LibrarySections.end())
      {
         std::optional<SectionMeasures> measures;
         if (auto outline = GetLibraryEntryOutline(pLibrary->GetGirderEntry(library_name.c_str())))
            measures = MeasureSection(*outline);
         found = m_LibrarySections.emplace(library_name, measures).first;
      }
      if (!found->second)
         continue;

      auto differences = m_pMatchComparison->Compare(section, *found->second);
      double difference = m_pMatchComparison->Difference(section, *found->second);
      ranked.emplace_back(difference, library_name);
      if (differences.empty())
         matches.emplace_back(library_name, difference);
      if (difference < closest_difference)
      {
         closest_difference = difference;
         closest_name = library_name;
         closest_differences = differences;
      }
      if (normalized_type_names.count(normalize_girder_name(T2A(library_name.c_str()))))
      {
         named_entry = library_name;
         named_differences = differences;
      }
   }

   if (!m_bLibrarySectionsReported)
   {
      auto n = std::count_if(m_LibrarySections.begin(), m_LibrarySections.end(), [](const auto& item) {return item.second.has_value(); });
      std::ostringstream os;
      os << n << " of " << library_names.size() - template_entries.size() << " library girders have a section to compare with.";
      if (!template_entries.empty())
      {
         os << " Not compared, since they came with the import template:";
         for (const auto& name : template_entries)
            os << " " << name << (&name == &template_entries.back() ? "." : ",");
      }
      std::vector<std::string> without;
      for (const auto& [name, measures] : m_LibrarySections)
         if (!measures)
            without.push_back(T2A(name.c_str()));
      if (!without.empty())
      {
         os << " Without: ";
         for (const auto& name : without)
            os << name << (&name == &without.back() ? "" : ", ");
      }
      WBFL::System::Logger::Info(os.str());
      m_bLibrarySectionsReported = true;
   }

   std::ostringstream os;
   os << "Section of " << beam_name << ": " << DescribeSection(section) << ". ";
   const GirderLibraryEntry* entry = nullptr;
   if (!named_entry.empty() && named_differences.empty())
   {
      // the name is confirmed by the section
      os << "Library girder " << T2A(named_entry.c_str()) << " has the girder type name and the same section.";
      entry = pLibrary->GetGirderEntry(named_entry.c_str());
   }
   else if (!matches.empty())
   {
      std::sort(matches.begin(), matches.end(), [](const auto& a, const auto& b) {return a.second < b.second; });
      os << "Library girder " << T2A(matches.front().first.c_str()) << " has the same section";
      if (1 < matches.size())
         os << " (" << matches.size() << " library girders do, this one is the closest)";
      if (!named_entry.empty())
      {
         os << ". The library girder with the girder type name, " << T2A(named_entry.c_str()) << ", has a different section (";
         for (const auto& d : named_differences)
            os << d << (&d == &named_differences.back() ? "" : ", ");
         os << ")";
      }
      os << ".";
      entry = pLibrary->GetGirderEntry(matches.front().first.c_str());
   }
   else
   {
      os << "No library girder has this section.";
      if (!closest_name.empty())
      {
         os << " The closest is " << T2A(closest_name.c_str()) << " (";
         for (const auto& d : closest_differences)
            os << d << (&d == &closest_differences.back() ? "" : ", ");
         os << ").";
      }

      // G1 step 4: fit the dimensions of every beam factory (a family has several, e.g. WF, NU, and AASHTO girders are
      // I-beams), starting from the factory's closest library entry and from its default dimensions (a fit can settle
      // near its start: a 58 in entry fitted to a 31 in girder may not find the fit the defaults do). The best fit makes a
      // new library entry with a generated strand grid; entries aren't cloned (the user, 2026-10-20). Every installed
      // beam factory is tried, so no configuration is assumed
      std::sort(ranked.begin(), ranked.end());
      struct Candidate
      {
         std::_tstring entry; // the library entry to clone, or empty for the factory's defaults
         std::shared_ptr<PGS::Beams::BeamFactory> factory;
         GirderDimensions start;
      };
      std::vector<Candidate> candidates;
      std::set<std::_tstring> factory_names;
      std::map<std::_tstring, std::_tstring> factory_entries; // factory name -> its closest library entry
      for (const auto& [difference, name] : ranked)
      {
         const auto* pEntry = pLibrary->GetGirderEntry(name.c_str());
         auto factory = pEntry->GetBeamFactory();
         if (factory && factory_names.insert(factory->GetName()).second)
         {
            candidates.push_back({ name, factory, pEntry->GetDimensions() }); // the entry's dimensions are a start for the fit
            factory_entries[factory->GetName()] = name;
         }
      }
      GET_IFACE2(m_Importer.GetBroker(), IDocumentType, pDocType);
      for (const auto& family_name : PGS::Library::BeamFamilyManager::GetBeamFamilyNames(pDocType->IsPGSpliceDocument() ? CATID_PGSpliceBeamFamily : CATID_PGSuperBeamFamily))
      {
         auto family = PGS::Library::BeamFamilyManager::GetBeamFamily(family_name);
         if (!family)
            continue;
         for (const auto& factory_name : family->GetFactoryNames())
         {
            auto factory = family->CreateFactory(factory_name);
            if (!factory)
               continue;
            auto entry = factory_entries.find(factory->GetName());
            if (entry == factory_entries.end() && !factory_names.insert(factory->GetName()).second)
               continue; // already a candidate from another family
            GirderDimensions start;
            const auto& names = factory->GetDimensionNames();
            const auto& defaults = factory->GetDefaultDimensions();
            for (size_t i = 0; i < names.size() && i < defaults.size(); i++)
               start.emplace_back(names[i], defaults[i]);
            if (entry != factory_entries.end())
               factory_entries.erase(entry); // its defaults once
            candidates.push_back({ std::_tstring(), factory, start });
         }
      }

      std::optional<DimensionFit> best_fit;
      const Candidate* best_candidate = nullptr;
      std::string how; // how the fit was found, for the log
      auto fit_start_time = std::chrono::steady_clock::now();
      // An accepted fit is better than one that isn't, whatever it started from (the new entry is made by the factory
      // either way). Otherwise the smaller difference is better
      auto rank = [](const Candidate&, const DimensionFit& fit)
         {
            return fit.differences.empty() ? 0 : 2;
         };
      std::vector<std::pair<const Candidate*, DimensionFit>> fits; // every fit considered, for the ties
      auto consider = [&](const Candidate& candidate, const std::optional<DimensionFit>& fit)
         {
            if (fit)
               fits.emplace_back(&candidate, *fit);
            if (fit && (!best_fit || rank(candidate, *fit) < rank(*best_candidate, *best_fit) ||
               (rank(candidate, *fit) == rank(*best_candidate, *best_fit) && fit->difference < best_fit->difference)))
            {
               best_fit = fit;
               best_candidate = &candidate;
            }
         };

      // First the library entries whose top and bottom flanges match the model's: girders of a series (e.g. the WSDOT
      // WF girders) have the same flanges, so only the height differs
      std::vector<Candidate> flange_candidates;
      for (const auto& [difference, name] : ranked)
      {
         const auto& measures = m_LibrarySections[name];
         if (measures && FlangesMatch(section, *measures, SectionTolerances()))
         {
            const auto* pEntry = pLibrary->GetGirderEntry(name.c_str());
            flange_candidates.push_back({ name, pEntry->GetBeamFactory(), pEntry->GetDimensions() });
         }
      }
      // The model's girder has a constant depth (the section is measured over its prismatic middle), so a fit must
      // make a girder of constant depth (MakeConstantDepth: e.g. a tapered I-beam fitted at one end has the other free)
      std::set<std::string> varying_depth; // factories that can't make the section as a girder of constant depth
      auto prismatic = [&varying_depth](const std::shared_ptr<PGS::Beams::BeamFactory>& factory, const std::optional<DimensionFit>& fit) -> std::optional<DimensionFit>
         {
            if (!fit)
               return fit;
            auto result = MakeConstantDepth(factory, *fit);
            if (!result)
               varying_depth.insert(std::string(CT2A(factory->GetName().c_str())));
            return result;
         };

      for (const auto& candidate : flange_candidates)
      {
         auto fit = prismatic(candidate.factory, m_pHeightFitter->Fit(candidate.factory, candidate.start, section, *m_pFitComparison));
         if (fit && fit->differences.empty())
            consider(candidate, fit);
      }
      if (best_fit)
      {
         how = "the flanges match, only the height is fitted";
      }
      else
      {
         // Otherwise all of the dimensions of every beam factory: a short fit from each start, then a full fit of the
         // five most promising factories (each from its better start). Fitting takes a while, so the progress window
         // says which fit is running
         GET_IFACE2(m_Importer.GetBroker(), IEAFProgress, pProgress);
         std::vector<std::pair<double, const Candidate*>> screened;
         size_t count = 0;
         for (const auto& candidate : candidates)
         {
            std::_tostringstream progress;
            progress << _T("Fitting the section of ") << A2T(beam_name.c_str()) << _T(": screening ") << ++count << _T(" of ") << candidates.size() << _T(" (") << candidate.factory->GetName() << _T(")");
            pProgress->UpdateMessage(progress.str().c_str());
            if (auto fit = prismatic(candidate.factory, m_pScreenFitter->Fit(candidate.factory, candidate.start, section, *m_pFitComparison)))
               screened.emplace_back(fit->difference, &candidate);
         }
         std::sort(screened.begin(), screened.end(), [](const auto& a, const auto& b) {return a.first < b.first; });
         std::vector<std::pair<double, const Candidate*>> promising;
         std::set<std::_tstring> promising_factories;
         for (const auto& s : screened)
         {
            if (promising.size() < 5 && promising_factories.insert(s.second->factory->GetName()).second)
               promising.push_back(s);
         }
         count = 0;
         for (const auto& [difference, candidate] : promising)
         {
            std::_tostringstream progress;
            progress << _T("Fitting the section of ") << A2T(beam_name.c_str()) << _T(": full fit ") << ++count << _T(" of ") << promising.size() << _T(" (") << candidate->factory->GetName() << _T(")");
            pProgress->UpdateMessage(progress.str().c_str());
            consider(*candidate, prismatic(candidate->factory, m_pFitter->Fit(candidate->factory, candidate->start, section, *m_pFitComparison)));
         }

         std::ostringstream os_how;
         os_how << "all dimensions fitted, " << promising_factories.size() << " of " << factory_names.size() << " beam factories fully fitted after screening; the closest:";
         for (size_t i = 0; i < promising.size(); i++)
            os_how << (i == 0 ? " " : ", ") << T2A(promising[i].second->factory->GetName().c_str()) << " " << std::fixed << std::setprecision(1) << promising[i].first;
         if (!varying_depth.empty())
         {
            os_how << "; can't make the section as a girder of constant depth:";
            for (const auto& name : varying_depth)
               os_how << " " << name << (&name == &*varying_depth.rbegin() ? "" : ",");
         }
         how = os_how.str();
      }
      auto fit_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - fit_start_time).count();

      // Several beam factories can make the same shape (e.g. the NU girder of the Nebraska NU Girder factory and of other
      // publishers' factories). The fits as good as the best (accepted, of the same rank, with outlines within the length
      // tolerance of each other) from other factories are ties: the user picks the factory, or, without a user (e.g. a
      // command line import), the one published by WSDOT, else the best fit
      if (best_fit && best_fit->differences.empty())
      {
         std::vector<std::pair<const Candidate*, const DimensionFit*>> ties{ { best_candidate, &*best_fit } };
         std::set<std::_tstring> tie_names{ best_candidate->factory->GetName() };
         for (const auto& [candidate, fit] : fits)
         {
            if (fit.differences.empty() && rank(*candidate, fit) == rank(*best_candidate, *best_fit) &&
               tie_names.insert(candidate->factory->GetName()).second &&
               OutlineDistance(fit.section.outline, best_fit->section.outline) <= SectionTolerances().length)
               ties.emplace_back(candidate, &fit);
         }
         // The model's girder has a constant depth: a factory made for such girders (its default girder has the same
         // height at both ends) is preferred to one made for girders that vary in depth (e.g. a tapered I-beam), which
         // only ties by being fitted with a constant depth
         auto made_for_constant_depth = [](const Candidate* candidate) {return HasConstantDepthDefaults(*candidate->factory); };
         if (std::any_of(ties.begin(), ties.end(), [&](const auto& tie) {return made_for_constant_depth(tie.first); }))
         {
            ties.erase(std::remove_if(ties.begin(), ties.end(), [&](const auto& tie) {return !made_for_constant_depth(tie.first); }), ties.end());
            if (std::find_if(ties.begin(), ties.end(), [&](const auto& tie) {return tie.first == best_candidate; }) == ties.end())
            {
               best_candidate = ties.front().first;
               best_fit = *ties.front().second;
            }
         }
         if (1 < ties.size())
         {
            tie_names.clear();
            for (const auto& tie : ties)
               tie_names.insert(tie.first->factory->GetName());

            auto is_wsdot = [](const std::_tstring& publisher)
               {
                  CString p(publisher.c_str());
                  p.MakeUpper();
                  return p == _T("WSDOT") || p.Find(_T("WASHINGTON STATE DEPARTMENT OF TRANSPORTATION")) != -1;
               };
            size_t default_choice = 0;
            for (size_t i = 0; i < ties.size(); i++)
            {
               if (is_wsdot(ties[i].first->factory->GetPublisher()))
               {
                  default_choice = i;
                  break;
               }
            }

            size_t choice = default_choice;
            std::string chosen_by = "published by " + std::string(T2A(ties[default_choice].first->factory->GetPublisher().c_str()));
            auto found = m_FactoryChoices.find(tie_names);
            if (found != m_FactoryChoices.end())
            {
               for (size_t i = 0; i < ties.size(); i++)
               {
                  if (ties[i].first->factory->GetName() == found->second)
                     choice = i;
               }
               chosen_by = "chosen earlier in this import";
            }
            else if (m_Importer.IsInteractive())
            {
               std::_tostringstream responses;
               for (const auto& [candidate, fit] : ties)
               {
                  responses << candidate->factory->GetName() << _T(" (") << candidate->factory->GetGirderFamilyName() << _T(", published by ") << candidate->factory->GetPublisher();
                  if (!candidate->entry.empty())
                     responses << _T(", from ") << candidate->entry;
                  responses << _T(")") << std::endl;
               }
               std::_tostringstream question;
               question << _T("The section of ") << A2T(beam_name.c_str()) << _T(" fits these beam factories equally. Select the beam factory for its library entry.");
               int result = AfxChoose(_T("Select Beam Factory"), question.str().c_str(), responses.str().c_str(), (int)default_choice, FALSE);
               if (0 <= result && result < (int)ties.size())
               {
                  choice = (size_t)result;
                  chosen_by = "chosen by the user";
               }
            }
            m_FactoryChoices[tie_names] = ties[choice].first->factory->GetName();

            os << " These beam factories fit the section equally:";
            for (const auto& [candidate, fit] : ties)
               os << " " << T2A(candidate->factory->GetName().c_str()) << " (" << T2A(candidate->factory->GetPublisher().c_str()) << ")" << (&candidate == &ties.back().first ? ";" : ",");
            os << " " << T2A(ties[choice].first->factory->GetName().c_str()) << " was " << chosen_by << ".";

            best_candidate = ties[choice].first;
            best_fit = *ties[choice].second;
         }
      }

      std::_tstring best_start = best_candidate ? best_candidate->entry : std::_tstring();
      std::string best_factory = best_candidate ? std::string(T2A(best_candidate->factory->GetName().c_str())) : std::string();

      if (best_fit && best_fit->differences.empty())
      {
         std::string grid;
         entry = CreateFittedEntry(best_candidate->factory, girder_type_names, beam_name, *best_fit, grid);
         os << " The " << best_factory << " beam factory (" << T2A(best_candidate->factory->GetGirderFamilyName().c_str()) << ") fits the section ("
            << how << ", from " << (best_start.empty() ? std::string("its default dimensions") : std::string(T2A(best_start.c_str()))) << ", "
            << std::fixed << std::setprecision(1) << fit_seconds << " s), so a new library entry, " << T2A(entry->GetName().c_str()) << ", was created with " << grid << ":";
         for (size_t i = 0; i < best_fit->dimensions.size(); i++)
            os << " " << T2A(best_fit->dimensions[i].first.c_str()) << " " << std::fixed << std::setprecision(3)
               << WBFL::Units::ConvertFromSysUnits(best_fit->dimensions[i].second, WBFL::Units::Measure::Inch) << " in" << (i + 1 < best_fit->dimensions.size() ? "," : ".");
         for (const auto& allowed : best_fit->allowed)
            os << " It differs locally: " << allowed << ".";
         m_LibrarySections[entry->GetName()] = best_fit->section;
      }
      else if (best_fit)
      {
         os << " The best fit, from " << (best_start.empty() ? "the defaults of the " + best_factory + " beam factory" : std::string(T2A(best_start.c_str())) + " (" + best_factory + ")")
            << " (" << how << ", " << std::fixed << std::setprecision(1) << fit_seconds << " s), didn't match the section (";
         for (const auto& d : best_fit->differences)
            os << d << (&d == &best_fit->differences.back() ? "" : ", ");
         os << "). The closest fit:";
         const auto& start_dimensions = best_candidate->start;
         for (size_t i = 0; i < best_fit->dimensions.size(); i++)
         {
            const auto& [name, value] = best_fit->dimensions[i];
            os << " " << T2A(name.c_str()) << " " << std::fixed << std::setprecision(3) << (i < start_dimensions.size() ? WBFL::Units::ConvertFromSysUnits(start_dimensions[i].second, WBFL::Units::Measure::Inch) : 0.0)
               << " -> " << WBFL::Units::ConvertFromSysUnits(value, WBFL::Units::Measure::Inch) << (i + 1 < best_fit->dimensions.size() ? "," : ".");
         }
      }
   }
   WBFL::System::Logger::Info(os.str());
   return entry;
}

namespace
{
   // Removes the library's project entries (editable; master library entries aren't) that nothing references
   template <class LIBRARY>
   void remove_unused_project_entries(LIBRARY& library, const std::_tstring& kind)
   {
      WBFL::Library::KeyListType keys;
      library.KeyList(keys);
      for (const auto& key : keys)
      {
         if (library.IsEditingEnabled(key.c_str()) && library.GetEntryRefCount(key.c_str()) == 0 && library.RemoveEntry(key.c_str()) == WBFL::Library::ILibrary::EntryRemoveOutcome::Ok)
            WBFL::System::Logger::Info(_T("Removed the unused ") + kind + _T(" library entry ") + key + _T(" that came with the import template."));
      }
   }
}

void CIfcBridgeImporter::RemoveUnusedTemplateEntries()
{
   GET_IFACE2(m_Importer.GetBroker(), ILibrary, pLibrary);
   remove_unused_project_entries(pLibrary->GetGirderLibrary(), _T("girder"));
   remove_unused_project_entries(pLibrary->GetTrafficBarrierLibrary(), _T("traffic barrier"));
}

bool CIfcBridgeImporter::IsUsableLibraryEntry(const std::_tstring& name)
{
   if (m_CreatedEntries.count(name))
      return true;
   GET_IFACE2(m_Importer.GetBroker(), ILibrary, pLibrary);
   const auto* pEntry = pLibrary->GetGirderEntry(name.c_str());
   return pEntry && !pEntry->IsEditingEnabled();
}

const GirderLibraryEntry* CIfcBridgeImporter::CreateFittedEntry(std::shared_ptr<PGS::Beams::BeamFactory> factory, const std::vector<std::string>& girder_type_names, const std::string& beam_name, const DimensionFit& fit, std::string& grid_description)
{
   USES_CONVERSION;
   GET_IFACE2(m_Importer.GetBroker(), ILibrary, pLibrary);
   auto& library = pLibrary->GetGirderLibrary();

   // the name: the girder type name from the model (else the beam's name) with " (IFC)", so it doesn't conflict with an
   // entry of a master library the project is opened with later (e.g. WSDOT's WF42G for a project imported under another
   // configuration), and " (2)", and so on, if it's taken
   std::_tstring base(A2T((girder_type_names.empty() ? beam_name : girder_type_names.front()).c_str()));
   base += _T(" (IFC)");
   std::_tstring name = base;
   for (int n = 2; pLibrary->GetGirderEntry(name.c_str()); n++)
   {
      std::_tostringstream os;
      os << base << _T(" (") << n << _T(")");
      name = os.str();
   }

   GirderLibraryEntry entry;
   entry.SetBeamFactory(factory); // its default dimensions
   for (const auto& [dimension, value] : fit.dimensions)
      entry.SetDimension(dimension, value, false /*the strand grid is generated below*/);

   // The fitted lengths are rounded, since a fit has measurement noise (e.g. D1 = 3.868 in for a drawn 3 7/8 in): to the
   // nearest 1/16 in with US units, else to the nearest millimeter. Not to the 1/8 in of PGSuper's Details Report (the
   // "<girder> Dimensions" table), which would lose real 1/16 in dimensions (WSDOT's WF66G W2 is 18 7/16 in). The
   // factory's default dimensions aren't fitted and are left as they are
   GET_IFACE2(m_Importer.GetBroker(), IEAFDisplayUnits, pDisplayUnits);
   bool bSIUnits = IS_SI_UNITS(pDisplayUnits);
   const auto& dimension_units = factory->GetDimensionUnits(bSIUnits);
   const auto& rounding_unit = (bSIUnits ? WBFL::Units::Measure::Millimeter : WBFL::Units::Measure::Inch);
   const Float64 increment = (bSIUnits ? 1.0 : 0.0625);
   std::ostringstream rounded;
   auto entry_dimensions = entry.GetDimensions();
   for (IndexType i = 0; i < entry_dimensions.size() && i < dimension_units.size(); i++)
   {
      const auto& [dimension, value] = entry_dimensions[i];
      auto pUnit = dimension_units[i];
      if (pUnit == (const WBFL::Units::Length*)BFDIMUNITBOOLEAN || pUnit == (const WBFL::Units::Length*)BFDIMUNITSCALAR)
         continue;
      if (std::none_of(fit.dimensions.begin(), fit.dimensions.end(), [&dimension](const auto& d) {return d.first == dimension; }))
         continue;

      Float64 rounded_value = WBFL::Units::ConvertToSysUnits(RoundOff(WBFL::Units::ConvertFromSysUnits(value, rounding_unit), increment), rounding_unit);
      entry.SetDimension(dimension, rounded_value, false);
      if (IsEqual(rounded_value, value))
         continue; // round-off noise, not worth reporting
      rounded <<(rounded.tellp() == 0 ? "" : ", ") << T2A(dimension.c_str()) << " " << std::fixed << std::setprecision(3) << WBFL::Units::ConvertFromSysUnits(value, rounding_unit)
         << " to " << WBFL::Units::ConvertFromSysUnits(rounded_value, rounding_unit);
   }
   if (rounded.tellp() != 0)
      WBFL::System::Logger::Info("New library entry " + std::string(T2A(name.c_str())) + ": the fitted dimensions are rounded to the nearest " + (bSIUnits ? "millimeter" : "1/16 in") + " (" + rounded.str() + (bSIUnits ? " mm" : " in") + ").");

   auto counts = GenerateStrandGrid(entry, fit.section.outline);
   std::ostringstream os;
   os << "a generated 2 in strand grid (" << counts[0] << " straight, " << counts[1] << " harped, and " << counts[2] << " temporary positions)";
   grid_description = os.str();

   GirderLibraryEntry::GirderEntryDataErrorVec errors;
   entry.ValidateData(&errors);
   for (const auto& error : errors)
      WBFL::System::Logger::Warning("New library entry " + std::string(T2A(name.c_str())) + ": " + std::string(T2A(error.GetErrorMsg().c_str())));

   library.AddEntry(entry, name.c_str());
   library.EnableEditing(name.c_str(), true);
   m_CreatedEntries.insert(name);
   return pLibrary->GetGirderEntry(name.c_str());
}

const GirderLibraryEntry* CIfcBridgeImporter::GetGirderLibraryEntry(IfcSchema::IfcBeam beam, const GirderCenterline& girder)
{
   USES_CONVERSION;

   auto beam_name = beam.Name().value_or("unnamed beam");
   auto girder_type_names = GetGirderTypeNames(beam);

   // the girder's section, at mid-length (end blocks and tapers are at the ends): from the profile of its swept solid
   // when it has one (exact), else cut from its triangulated geometry. A profile that doesn't agree with the cut isn't
   // the girder's section (e.g. a clipping half space or an opening through mid-length), so the cut is used
   std::optional<SectionMeasures> section;
   std::optional<SectionOutline> cut;
   if (girder.mesh)
      cut = CutGirderSection(*girder.mesh, girder.start, girder.end, 0.5);

   std::string source, why_not;
   auto profile = m_pProfileReader ? m_pProfileReader->Read(beam, girder, source, why_not) : std::nullopt;
   if (profile && cut)
   {
      const Float64 agreement = WBFL::Units::ConvertToSysUnits(0.5, WBFL::Units::Measure::Inch);
      Float64 distance = OutlineDistance(*profile, *cut);
      if (agreement < distance)
      {
         std::ostringstream os;
         os << "The profile of " << beam_name << "'s " << source << " is up to " << std::fixed << std::setprecision(2) << WBFL::Units::ConvertFromSysUnits(distance, WBFL::Units::Measure::Inch)
            << " in from the section cut from its geometry, so the cut section is used.";
         WBFL::System::Logger::Info(os.str());
         profile.reset();
      }
   }
   else if (!profile && !source.empty())
   {
      // the body is a swept solid, but its section can't be read from it
      WBFL::System::Logger::Info("The section of " + beam_name + " isn't read from its profile: " + why_not + ".");
   }

   if (profile)
   {
      section = MeasureSection(*profile);
      m_SectionSources[source]++;
   }
   else if (cut)
   {
      section = MeasureSection(*cut);
      m_SectionSources[""]++;
   }
   else if (girder.mesh)
      WBFL::System::Logger::Info("The section of " + beam_name + " couldn't be cut from its geometry. The girder type is found by name.");

   auto found = std::find_if(m_GirderMatches.begin(), m_GirderMatches.end(), [&](const GirderMatch& match)
      {
         if (match.names != girder_type_names || match.section.has_value() != section.has_value())
            return false;
         return !section || m_pMatchComparison->Compare(*section, *match.section).empty() || SameGirderSection(*section, *match.section);
      });
   if (found != m_GirderMatches.end())
   {
      if (section && found->entry)
         WBFL::System::Logger::Info("Section of " + beam_name + ": the same as an earlier girder's, so " + std::string(CT2A(found->entry->GetName().c_str())) + " is used without fitting again.");
      return found->entry;
   }

   if (girder_type_names.empty())
      CIfcImporter::GetTargetReader().ReportNotFound("girder.type_names", beam, beam_name);

   if (section)
   {
      if (auto entry = MatchLibraryEntry(beam_name, girder_type_names, *section))
      {
         m_GirderMatches.push_back({ girder_type_names, section, entry });
         return entry;
      }
   }

   GET_IFACE2_NOCHECK(m_Importer.GetBroker(), ILibrary, pLibrary); // not used when no name is found
   GET_IFACE2(m_Importer.GetBroker(), ILibraryNames, pLibNames);
   std::vector<std::_tstring> library_names;
   pLibNames->EnumGirderNames(&library_names); // all girder families

   // Exact match on any of the names (ignoring case, spaces, and punctuation).
   // Otherwise, use the library girder with the most similar name.
   // Ultimately, girders that aren't in the library should be created, or the user
   // prompted to pick or create one. See devdocs/IfcImportPlan.md
   const GirderLibraryEntry* girder_library_entry = nullptr;
   std::_tstring best_name;
   double best_similarity = -1.0;
   for (const auto& girder_type_name : girder_type_names)
   {
      auto normalized_type_name = normalize_girder_name(girder_type_name);
      for (const auto& library_name : library_names)
      {
         double similarity = girder_name_similarity(normalized_type_name, normalize_girder_name(T2A(library_name.c_str())));
         if (best_similarity < similarity)
         {
            best_similarity = similarity;
            best_name = library_name;
         }
      }
   }

   // Names this dissimilar aren't really a match. Fall back to the first I-Beam, or the first girder of any kind
   const double min_similarity = 0.5;
   bool bFallback = (best_similarity < min_similarity);
   if (bFallback)
   {
      std::vector<std::_tstring> ibeam_names;
      pLibNames->EnumGirderNames(_T("I-Beam"), &ibeam_names);
      best_name = !ibeam_names.empty() ? ibeam_names.front() : (!library_names.empty() ? library_names.front() : std::_tstring());
   }

   if (!best_name.empty())
      girder_library_entry = pLibrary->GetGirderEntry(best_name.c_str());

   if (best_similarity < 1.0)
   {
      std::ostringstream os;
      os << "Girder type of " << beam.Name().value_or("unnamed beam") << " ";
      if (girder_type_names.empty())
      {
         os << "could not be determined";
      }
      else
      {
         os << "(";
         for (const auto& name : girder_type_names)
            os << "\"" << name << "\"" << (&name == &girder_type_names.back() ? "" : ", ");
         os << ") was not found in the library";
      }
      if (bFallback)
         os << ". No similar girder in the library. Using " << (best_name.empty() ? "(none)" : T2A(best_name.c_str()));
      else
         os << ". Using best match " << T2A(best_name.c_str()) << " (similarity " << std::fixed << std::setprecision(2) << best_similarity << ")";

      WBFL::System::Logger::Info(os.str().c_str());
   }

   m_GirderMatches.push_back({ girder_type_names, section, girder_library_entry });
   return girder_library_entry;
}

bool CIfcBridgeImporter::DeriveAlignmentFromDeck(ifcopenshell::file& file)
{
   return create_alignment_from_deck(m_Importer.GetBroker(), file);
}

void CIfcBridgeImporter::Experiment(ifcopenshell::file& file)
{
   //get_beam_spacing(file);
}

