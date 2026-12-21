/**
 * Tests for the text of one material in a dropdown,
 * e.g. "Serological pipette 5mL — Sarstedt · 102667".
 */

import { describe, expect, it } from 'vitest'

import { buildInventoryMaterialOptionLabel } from '~/utils/inventoryMaterialOptionLabel'

const sarstedt = { id: 2, name: 'Sarstedt', label: 'Sarstedt' }
const greiner = { id: 3, name: 'Greiner bio-one', label: 'Greiner bio-one' }

const materialWithNameOnly = {
  id: 7,
  product_name: 'Serological pipette 5mL',
  vendor: null,
  manufacturer: null,
  vendor_catalog_number: null,
  manufacturer_catalog_number: null,
}

describe('buildInventoryMaterialOptionLabel', () => {
  it('shows vendor and vendor catalog number after the name', () => {
    const label = buildInventoryMaterialOptionLabel({
      ...materialWithNameOnly,
      vendor: sarstedt,
      vendor_catalog_number: '102667',
      manufacturer: greiner,
      manufacturer_catalog_number: '606180',
    })

    expect(label).toBe('Serological pipette 5mL — Sarstedt · 102667')
  })

  it('uses the manufacturer when there is no vendor', () => {
    const label = buildInventoryMaterialOptionLabel({
      ...materialWithNameOnly,
      manufacturer: greiner,
      manufacturer_catalog_number: '606180',
    })

    expect(label).toBe('Serological pipette 5mL — Greiner bio-one · 606180')
  })

  it('uses the manufacturer catalog number when the vendor has none', () => {
    const label = buildInventoryMaterialOptionLabel({
      ...materialWithNameOnly,
      vendor: sarstedt,
      manufacturer: greiner,
      manufacturer_catalog_number: '606180',
    })

    expect(label).toBe('Serological pipette 5mL — Sarstedt · 606180')
  })

  it('shows only the vendor when there is no catalog number', () => {
    const label = buildInventoryMaterialOptionLabel({ ...materialWithNameOnly, vendor: sarstedt })

    expect(label).toBe('Serological pipette 5mL — Sarstedt')
  })

  it('shows only the name when nothing else is known', () => {
    expect(buildInventoryMaterialOptionLabel(materialWithNameOnly)).toBe('Serological pipette 5mL')
  })

  it('falls back to the material number when the name is empty', () => {
    const label = buildInventoryMaterialOptionLabel({ ...materialWithNameOnly, product_name: '' })

    expect(label).toBe('Material #7')
  })
})
